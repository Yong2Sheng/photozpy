"""Notebook and Python previews for the same header-only planner."""

from __future__ import annotations

from html import escape
from io import BytesIO

import astropy.units as u
from astropy.time import Time
import numpy as np

from ..calibration._calibration_io import ImageInput
from ..sources import Sources
from ._binning import TimeBinning
from ._manual_browser import brush_frame, exposure_fingerprint, read_brush_export
from ._planning import LightCurvePlan, _build_plan, _read_exposures


def _timestamp(time: Time) -> str:
    """Format an Astropy time as a UTC ISO timestamp with nanosecond precision."""
    value = time.utc.copy()
    value.precision = 9
    return value.isot


def _selected(table, field: str, source: str):
    """Select table rows for one observation field and source."""
    return table[(table['field_name'] == field) & (table['source_name'] == source)]


def _plot_sources(ax, plan: LightCurvePlan, field: str, source: str, origin: Time) -> None:
    """Draw exposure midpoints and planned bins relative to the chart origin."""
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    exposure_rows = plan.exposures[plan.exposures['field_name'] == field]
    memberships = _selected(plan.membership, field, source)
    bins = _selected(plan.bins, field, source)
    groups = _selected(plan.groups, field, source)
    offset = (exposure_rows['midpoint'] - origin).sec
    assigned = ~memberships['bin_id'].mask
    for row in bins:
        left, right = (row['start'] - origin).sec, (row['end'] - origin).sec
        ax.axvspan(left, right, color='tab:blue' if row['n_exposures'] else '0.7', alpha=0.12)
    ax.scatter(offset[assigned], np.zeros(sum(assigned)), marker='|', color='0.2', label='Exposure')
    if np.any(~assigned):
        ax.scatter(offset[~assigned], np.zeros(sum(~assigned)), marker='x', color='0.5', label='Unassigned')
    for band in dict.fromkeys(groups['filter']):
        rows = groups[groups['filter'] == band]
        ax.scatter((rows['time'] - origin).sec, rows['n_exposures'], label=band)
    ax.set(title=f'{source} · {field}', xlabel='UTC', ylabel='Exposures per bin', ylim=(-0.3, None))
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda sec, _: _timestamp(origin + sec * u.s)[5:19].replace('T', '\n')))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(loc='best', fontsize='small')


def _figure(plan: LightCurvePlan):
    """Return a Matplotlib figure with exposure and bin timelines per source."""
    from matplotlib import pyplot as plt

    if not isinstance(plan, LightCurvePlan):
        raise TypeError('plan must be a LightCurvePlan.')
    rows = plan.summary
    with plt.ioff():
        figure, axes = plt.subplots(len(rows), 1, squeeze=False,
                                    figsize=(10, 3.1 * len(rows)), layout='constrained')
    for axis, row in zip(axes[:, 0], rows):
        field, source = row['field_name'], row['source_name']
        origin = plan.exposures['midpoint'][plan.exposures['field_name'] == field][0]
        _plot_sources(axis, plan, field, source, origin)
    return figure


def _parse_intervals(text: str) -> TimeBinning:
    """Parse comma-separated UTC interval boundaries into a TimeBinning rule."""
    rows = [line.split(',') for line in text.strip().splitlines() if line.strip()]
    if not rows or any(len(row) != 2 for row in rows):
        raise ValueError('Enter one UTC start, end pair per line.')
    starts, ends = zip(*(tuple(value.strip() for value in row) for row in rows))
    return TimeBinning.intervals(starts=Time(starts, scale='utc'), ends=Time(ends, scale='utc'))


_LANE_LEVEL = 1.4  # Y of the exposures lane inside one filter block.
_BAR_TOP = .62  # Tallest bar inside one filter block.
_BLOCK_HEIGHT = 2.3  # Vertical units per filter block.
_BIN_LANE = 1.1  # Below this height inside a block sits the frames-per-bin lane.
_FILTER_COLORS = ['#174677', '#2c6fbb', '#2ca02c', '#9467bd', '#8c564b', '#d62728']
# Extra figure height per filter row so several filters stay readable.
_HEIGHT_STEP = 1.05

# Starting width for "Fit notebook". ipympl reads mouse positions as CSS pixels
# times the device ratio and writes its own pixel width onto the canvas, so a
# chart stretched with CSS would put every drag at the wrong time. Fit mode
# therefore keeps the canvas at a size that clears a typical cell and enables
# ipympl's own corner handle for an exact width.
_FIT_WIDTH = 800

# ipympl only sets "pointer" and "nw-resize" on its canvas; a horizontal
# resize cursor on drag comes from the surrounding page. Force a crosshair on
# the chart while manual intervals are editable so dense exposures stay easy
# to aim at.
_CURSOR_STYLE = (
    '<style>'
    '.photozpy-brushing .photozpy-chart-scroll,'
    '.photozpy-brushing .photozpy-chart-scroll canvas,'
    '.photozpy-brushing .photozpy-chart-scroll img'
    '{cursor:crosshair !important}'
    '</style>'
)


def _plot_editor_timeline(ax, plan, origin, selected, *, valid, manual, bands=None):
    """Keep the single-filter look: per filter, exposures over frames per bin."""
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    exposures, membership = plan.exposures, plan.membership
    midpoints = (exposures['midpoint'] - origin).sec
    # Telescope filter order keeps rows stable between redraws.
    bands = list(bands) if bands else list(dict.fromkeys(exposures['filter']))
    bins = plan.bins if valid else plan.bins[:0]
    assigned = ~membership['bin_id'].mask if valid else np.zeros(len(midpoints), dtype=bool)
    # Membership rows are grouped per filter, so join them by exposure id.
    bin_by_exposure = {
        int(row['exposure_id']): int(row['bin_id'])
        for row in membership[assigned]
    }
    exposed = np.array([int(value) in bin_by_exposure for value in exposures['exposure_id']])
    colors = np.where(assigned, '#174677', '#387bb6' if manual else '#8996a8')
    lo = np.min((exposures['start'] - origin).sec)
    hi = np.max((exposures['end'] - origin).sec)
    if len(bins):
        lo = min(lo, (bins['start'] - origin).sec.min())
        hi = max(hi, (bins['end'] - origin).sec.max())

    ticks, labels = [], []
    for row, band in enumerate(bands):
        base = (len(bands) - 1 - row) * _BLOCK_HEIGHT
        # Bins are numbered per filter, so each block uses its own subset.
        band_bins = bins[bins['filter'] == band] if len(bins) else bins
        left = (band_bins['start'] - origin).sec
        right = (band_bins['end'] - origin).sec
        ids = [int(bid) for bid in band_bins['bin_id']]
        width = (right - left) if len(ids) else np.zeros(0)
        mask = np.asarray(exposures['filter'] == band)
        counts = dict.fromkeys(ids, 0)
        for exposure_id in np.flatnonzero(mask & exposed):
            counts[bin_by_exposure[int(exposure_id)]] += 1
        peak = max([1, *counts.values()])
        if row:
            # Separate neighbouring filters with a rule, not a colour.
            ax.axhline(base + 1.85, color='#64748b', linewidth=1.2)
        ax.axhline(base, color='#cbd5e1', linewidth=0.8)
        ax.axhline(base + _BAR_TOP, color='#dce4ed', linewidth=0.6, zorder=0)
        ax.axhline(base + _LANE_LEVEL, color='#cbd5e1', linewidth=0.8)
        if manual:
            ax.axhspan(base + _LANE_LEVEL - .5, base + _LANE_LEVEL + .4,
                       color='#e9f3fc', zorder=0)
        ax.vlines(midpoints[mask], base + _LANE_LEVEL - .17, base + _LANE_LEVEL + .17,
                  colors=colors[mask], linewidth=1.3)
        if len(ids):
            active = (band_bins['bin_id'] == selected[1]
                      if selected is not None and selected[0] == band
                      else np.zeros(len(ids), dtype=bool))
            ax.bar(left, _BAR_TOP * np.array([counts[bid] for bid in ids]) / peak,
                   width=width, bottom=base, align='edge', linewidth=0,
                   color=np.where(active, '#174677', '#72a9d7'))
            if np.any(active):
                index = np.flatnonzero(active)[0]
                ax.axvspan(left[index], right[index], color='#2563a6', alpha=.12, zorder=1)
        ticks += [base + _LANE_LEVEL, base + _BAR_TOP, base]
        labels += [band, f'{peak} frame{"s" if peak != 1 else ""}/bin', '0 frames/bin']

    if manual and not len(bins):
        ax.text(.5, .3, 'No manual bins yet', transform=ax.get_yaxis_transform(),
                ha='center', color='#526681')
    padding = max(.01, (hi - lo) * .025)
    ax.set(xlim=(lo - padding, hi + padding),
           ylim=(-.2, (len(bands) - 1) * _BLOCK_HEIGHT + _LANE_LEVEL + .45),
           yticks=ticks, yticklabels=labels, xlabel='UTC')
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.xaxis.set_major_formatter(FuncFormatter(
        lambda sec, _: _timestamp(origin + sec * u.s)[5:19].replace('T', ' ')
    ))
    ax.tick_params(axis='y', length=0, labelsize=8)
    for label in ax.get_yticklabels():
        if label.get_text() in bands:
            label.set_fontweight('bold')
            label.set_fontsize(9.5)
            label.set_color('#0f172a')
    ax.spines[['top', 'right', 'left']].set_visible(False)


class TimeBinningEditor:
    """Live notebook controls. ``value`` holds the last confirmed rule."""

    def __init__(self, images: ImageInput, sources: Sources, default_time_scale: str | None):
        """Build notebook controls for configuring one source's binning by filter."""
        from ipywidgets import Button, Checkbox, Dropdown, FileUpload, FloatText, HBox, HTML, Image
        from ipywidgets import Layout, Text, Textarea, VBox
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        try:
            from ipympl.backend_nbagg import Canvas, FigureManager
        except ModuleNotFoundError as exc:
            if exc.name != 'ipympl':
                raise
            Canvas = None

        if not isinstance(sources, Sources) or len(sources) != 1:
            raise ValueError('The editor requires a single-source Sources selection.')
        self.value: TimeBinning | None = None
        self._sources = sources
        self._exposures = _read_exposures(images, sources, default_time_scale)
        self._origin = self._exposures[0].midpoint
        order = {name: i for i, name in enumerate(
            sources.source_info.observation_field.telescope.filters())}
        self._bands = sorted({item.band for item in self._exposures},
                             key=lambda name: (order.get(name, len(order)), name))
        self._brush_midpoints = [float((item.midpoint - self._origin).sec) for item in self._exposures]
        info = sources.source_info
        self._brush_id = exposure_fingerprint(
            info.observation_field.field_name, info.source_name, _timestamp(self._origin),
            self._brush_midpoints,
        )
        self._brush_seed = None
        self._span = None
        spec = sources.get_time_binning() or TimeBinning.per_exposure()
        self._mode = Dropdown(options=[('Per exposure', 'per_exposure'), ('Fixed duration', 'fixed'),
                                       ('Manual intervals', 'intervals')], value=spec.mode, description='Binning')
        self._height = Dropdown(options=[('Compact', 1.85), ('Tall', 2.85)], description='Chart height')
        self._chart_width = Dropdown(
            options=[('Fit notebook', 'fit'), ('900 px', 900), ('1200 px', 1200),
                     ('1600 px', 1600), ('2200 px', 2200)],
            value='fit', description='Chart width', style={'description_width': 'initial'},
        )
        self._width = FloatText(value=spec.width.to_value(u.s) if spec.width is not None else 3600,
                                description='Width (s)')
        anchor = self._origin if spec.origin is None else spec.origin
        self._anchor = Text(value=_timestamp(anchor), description='Origin (UTC)')
        self._intervals = Textarea(
            value='\n'.join(f'{_timestamp(start)}, {_timestamp(end)}' for start, end in zip(spec.starts, spec.ends))
            if spec.mode == 'intervals' else '',
            placeholder='2026-05-03T01:00:00, 2026-05-03T01:02:00', layout={'width': '100%'},
        )
        clear = Button(description='Clear intervals', layout=Layout(width='auto'))
        clear.on_click(self._clear_intervals)
        self._fixed_controls = HBox([self._width, self._anchor])
        self._manual_controls = VBox([
            clear, HTML('Optional: type or edit UTC intervals (one start, end pair per line).'),
            self._intervals,
        ])
        self._message = HTML()
        self._filter = Dropdown(
            options=[('All filters (linked)', None)] + [(band, band) for band in self._bands],
            value=None, description='Filter', style={'description_width': 'initial'},
            layout=Layout(width='auto'),
        )
        self._apply = Button(description='Apply to other filters', layout=Layout(width='auto'))
        self._apply.on_click(self._apply_to_others)
        self._loading = False
        self._use_browser = Checkbox(description='Use browser timeline', indent=False)
        self._browser_brush = HTML()
        self._brush_upload = FileUpload(accept='.json', description='Import intervals', multiple=False)
        self._brush_upload.observe(self._import_brush, 'value')
        self._bin = Dropdown(description='Inspect bin', layout=Layout(width='auto'))
        self._detail = HTML()
        self._confirm = Button(description='Use this rule', button_style='primary')
        self._confirm.on_click(self._confirm_rule)
        fit = self._chart_width.value == 'fit'
        nominal = _FIT_WIDTH if fit else self._chart_width.value
        self._figure = Figure(figsize=(nominal / 100, self._chart_height()),
                              dpi=100, layout='constrained')
        self._ax = self._figure.subplots()
        self._interactive = Canvas is not None
        self._canvas_ready = False
        self._image = Image(format='png', layout=Layout(width='100%'))
        self._canvas_slot = None
        self._canvas = None
        if self._interactive:
            canvas = Canvas(self._figure)
            self._canvas = canvas
            FigureManager(canvas, 0)
            canvas.header_visible = False
            canvas.footer_visible = False
            canvas.toolbar_visible = False
            canvas.resizable = fit
            # The kernel can import ipympl even when the browser cannot load
            # its widget model. Mount the canvas in a clipped slot until the
            # browser confirms that its view initialized.
            self._canvas_slot = VBox(
                [canvas], layout=Layout(height='0px', overflow='hidden', visibility='hidden'),
            )
            canvas.on_msg(self._canvas_initialized)
        else:
            FigureCanvasAgg(self._figure)
        self._figure.canvas.mpl_connect('button_press_event', self._click_bin)
        charts = [self._image]
        if self._canvas_slot is not None:
            charts.append(self._canvas_slot)
        charts.append(self._browser_brush)
        self._chart = VBox(charts, layout=Layout(
            width='100%' if fit else f'{nominal}px',
            flex='1 1 auto' if fit else '0 0 auto',
        ))
        self._chart_scroll = HBox([self._chart], layout=Layout(
            width='100%', min_width='0', max_width='100%',
            overflow='visible' if fit else 'auto hidden',
        ))
        self._chart_scroll.add_class('photozpy-chart-scroll')
        self._manual_hint = HTML()
        self._bin_hint = HTML('Click a bar to inspect its bin.')
        self.widget = VBox([
            HTML(_CURSOR_STYLE + f'<strong>Time binning · {escape(info.source_name)}</strong>'),
            HBox([self._filter, self._mode, self._height, self._chart_width],
                 layout=Layout(flex_flow='row wrap')),
            self._fixed_controls, self._use_browser, self._manual_hint, self._chart_scroll,
            self._brush_upload, self._manual_controls, self._message, self._bin_hint, self._bin,
            self._detail, HBox([self._confirm, self._apply]),
        ], layout=Layout(width='100%', min_width='0'))
        self._brush_cursor = False
        for control in (self._mode, self._width, self._anchor, self._intervals, self._use_browser):
            control.observe(self._refresh, 'value')
        self._filter.observe(self._load_filter, 'value')
        self._refresh()
        self._bin.observe(self._show_bin, 'value')
        self._height.observe(self._resize_chart, 'value')
        self._chart_width.observe(self._resize_chart, 'value')

    def _canvas_initialized(self, _canvas, content, _buffers) -> None:
        """Enable the interactive canvas after its front end reports readiness."""
        if content.get('type') != 'initialized' or self._canvas_ready:
            return
        self._canvas_ready = True
        self._canvas_slot.layout.height = None
        self._canvas_slot.layout.overflow = 'visible'
        self._canvas_slot.layout.visibility = 'visible'
        if self._mode.value == 'intervals' and not self._use_browser.value:
            # Keep an in-progress browser selection visible on a late handshake.
            self._use_browser.value = True
        else:
            self._refresh()

    def _chart_height(self) -> float:
        """Grow the figure with the filter count so every row keeps its lane."""
        return self._height.value + _HEIGHT_STEP * (len(self._bands) - 1)

    def _resize_chart(self, _change) -> None:
        """Fit the chart to its container or restore a scrollable fixed width."""
        fit = self._chart_width.value == 'fit'
        width = _FIT_WIDTH if fit else self._chart_width.value
        self._chart.layout.width = '100%' if fit else f'{width}px'
        self._chart.layout.flex = '1 1 auto' if fit else '0 0 auto'
        self._chart_scroll.layout.overflow = 'visible' if fit else 'auto hidden'
        if self._canvas is not None:
            self._canvas.resizable = fit
        self._figure.set_size_inches(width / 100, self._chart_height())
        self._show_bin()

    def _set_brush_cursor(self, enabled: bool) -> None:
        """Switch between the interval selection and default cursors."""
        if enabled == self._brush_cursor:
            return
        if enabled:
            self.widget.add_class('photozpy-brushing')
        else:
            self.widget.remove_class('photozpy-brushing')
        self._brush_cursor = enabled

    def _import_brush(self, change) -> None:
        """Import manual intervals exported by the browser selection tool."""
        if not change['new']:
            return
        try:
            offsets = read_brush_export(change['new'][0]['content'], self._brush_id)
            lines = [
                f'{_timestamp(self._origin + start * u.s)}, {_timestamp(self._origin + end * u.s)}'
                for start, end in offsets
            ]
            text = '\n'.join(lines)
            _parse_intervals(text)
        except (ValueError, OverflowError) as exc:
            self._message.value = escape(str(exc))
        else:
            self._intervals.value = text
            self._message.value += ' · Intervals imported.'
        finally:
            self._brush_upload.value = ()

    def _rule(self) -> TimeBinning:
        """Build a time-binning rule from the active controls."""
        if self._mode.value == 'per_exposure':
            return TimeBinning.per_exposure()
        if self._mode.value == 'fixed':
            return TimeBinning.fixed(self._width.value * u.s, origin=Time(self._anchor.value, scale='utc'))
        return _parse_intervals(self._intervals.value)

    def _append_window(self, start: Time, end: Time) -> None:
        """Add an interval containing an exposure midpoint after validating it."""
        if not any(start <= e.midpoint < end for e in self._exposures):
            self._message.value = 'The selected range contains no exposure midpoints.'
            return
        row = f'{_timestamp(start)}, {_timestamp(end)}'
        current = self._intervals.value.strip()
        if row in current.splitlines():
            self._message.value = 'This interval is already in the list.'
            return
        candidate = '\n'.join(filter(None, (current, row)))
        try:
            _parse_intervals(candidate)
        except ValueError as exc:
            self._message.value = escape(str(exc))
            return
        self._intervals.value = candidate

    def _clear_intervals(self, _button) -> None:
        """Clear the manual interval list."""
        self._intervals.value = ''

    def _on_span(self, left: float, right: float) -> None:
        """Convert the selected plot offsets to absolute interval times."""
        self._append_window(self._origin + left * u.s, self._origin + right * u.s)

    def _click_bin(self, event) -> None:
        """Select the bin under a chart click in the bin lane."""
        if (not self._valid_plan or event.inaxes is not self._ax or event.button != 1
                or event.xdata is None or event.ydata is None):
            return
        if event.ydata % _BLOCK_HEIGHT >= _BIN_LANE:
            return
        row = int(event.ydata // _BLOCK_HEIGHT)
        index = len(self._bands) - 1 - row
        if not 0 <= index < len(self._bands):
            return
        bins = self._plan.bins
        if 'filter' in bins.colnames:
            bins = bins[bins['filter'] == self._bands[index]]
        left = (bins['start'] - self._origin).sec
        right = (bins['end'] - self._origin).sec
        # Use the whole bin lane at that time so short bars are easy to click.
        matches = bins[(left <= event.xdata) & (event.xdata < right) & (bins['n_exposures'] > 0)]
        if len(matches):
            self._bin.value = (str(matches[0]['filter']), int(matches[0]['bin_id']))

    def _refresh(self, _change=None) -> None:
        """Rebuild the provisional plan and synchronize the editor controls."""
        if self._loading:
            return
        mode = self._mode.value
        self._set_brush_cursor(mode == 'intervals')
        self._fixed_controls.layout.display = '' if mode == 'fixed' else 'none'
        self._manual_controls.layout.display = '' if mode == 'intervals' else 'none'
        fallback_brush = mode == 'intervals' and (self._use_browser.value or not self._canvas_ready)
        self._use_browser.layout.display = '' if mode == 'intervals' and self._canvas_ready else 'none'
        self._manual_hint.layout.display = '' if mode == 'intervals' and not fallback_brush else 'none'
        self._manual_hint.value = 'Drag across the upper blue lane. Release to add a bin.'
        self._browser_brush.layout.display = '' if fallback_brush else 'none'
        self._brush_upload.layout.display = '' if fallback_brush else 'none'
        self._image.layout.display = 'none' if self._canvas_ready or fallback_brush else ''
        if self._canvas_slot is not None:
            self._canvas_slot.layout.display = 'none' if self._canvas_ready and fallback_brush else ''
        if fallback_brush and self._intervals.value != self._brush_seed:
            try:
                rule = _parse_intervals(self._intervals.value)
                starts = (rule.starts - self._origin).sec
                ends = (rule.ends - self._origin).sec
                intervals = [[float(start), float(end)] for start, end in zip(starts, ends)]
            except ValueError:
                intervals = []
            self._browser_brush.value = brush_frame(self._brush_midpoints, self._brush_id, intervals)
            self._brush_seed = self._intervals.value
        try:
            plan = _build_plan(self._exposures, self._sources, self._rule(),
                               override_filter=self._filter.value)
            row = plan.summary[0]
            self._message.value = (
                f'{row["n_exposures"]} exposures · {row["n_bins"]} occupied bins · '
                f'{row["n_empty"]} empty bins · {row["n_unassigned"]} unassigned · '
                f'{row["n_groups"]} filter groups'
            )
            self._confirm.disabled = False
        except ValueError as exc:
            # A blank manual editor still needs an exposure timeline to start from.
            plan = _build_plan(self._exposures, self._sources, TimeBinning.per_exposure())
            if mode == 'intervals' and not self._intervals.value.strip():
                hint = ('Draw bins above, download the intervals, then import them together.' if fallback_brush
                        else 'Drag in the upper blue lane to start.')
                self._message.value = f'{len(self._exposures)} exposures available · {hint}'
            else:
                self._message.value = escape(str(exc))
            self._confirm.disabled = True
        self._plan = plan
        self._valid_plan = not self._confirm.disabled
        selected = self._bin.value
        options = [
            (f"{row['filter']} · Bin {i + 1} · {_timestamp(row['start'])[:23].replace('T', ' ')} UTC · "
             f"{row['n_exposures']} exposure(s)", (str(row['filter']), int(row['bin_id'])))
            for i, row in enumerate(plan.bins) if self._valid_plan and row['n_exposures']
        ]
        self._bin.options = options
        if options:
            self._bin.value = selected if selected in {value for _, value in options} else options[0][1]
        self._bin.disabled = not options
        self._bin.layout.display = '' if options else 'none'
        self._bin_hint.layout.display = '' if options and self._canvas_ready and not fallback_brush else 'none'
        self._show_bin()

    def _show_bin(self, _change=None) -> None:
        """Update the bin detail, chart, and interval selector."""
        from matplotlib.widgets import SpanSelector

        class ExposureSpan(SpanSelector):
            """Limit interval selection to the exposure lanes."""

            def ignore(self, event):
                """Ignore new drag gestures in the bin lane."""
                # A press on the bin row is reserved for inspection.
                return super().ignore(event) or (
                    event.name == 'button_press_event' and event.ydata is not None
                    and event.ydata % _BLOCK_HEIGHT < _BIN_LANE
                )

        selected = self._bin.value
        groups = self._plan.groups
        rows = (groups[(groups['filter'] == selected[0]) & (groups['bin_id'] == selected[1])]
                if selected is not None else groups[:0])
        self._detail.value = '<br>'.join(
            f"{escape(row['filter'])} · {row['n_exposures']} exposure(s) · "
            f"{row['exptime_sum'].to_value(u.s):.3g} s total · "
            f"{row['span'].to_value(u.s):.3g} s span · "
            f"center {_timestamp(row['time'])[:23].replace('T', ' ')} UTC"
            + (f" · {row['gap'].to_value(u.s):.3g} s since previous bin" if np.isfinite(row['gap']) else '')
            for row in rows
        )
        if self._span is not None:
            self._span.disconnect_events()
            self._span = None
        self._ax.clear()
        _plot_editor_timeline(
            self._ax, self._plan, self._origin, selected, valid=self._valid_plan,
            manual=self._mode.value == 'intervals' and self._canvas_ready,
            bands=self._bands,
        )
        if self._mode.value == 'intervals':
            self._span = ExposureSpan(self._ax, self._on_span, 'horizontal', button=1,
                                      props={'facecolor': 'tab:blue', 'alpha': 0.3})
        if self._canvas_ready:
            self._figure.canvas.draw_idle()
        else:
            buffer = BytesIO()
            self._figure.savefig(buffer, format='png', dpi=145)
            self._image.value = buffer.getvalue()

    def _confirm_rule(self, _button) -> None:
        """Save the active rule for the selected filter."""
        self.value = self._rule()
        self._sources.set_time_binning(self.value, filter_name=self._filter.value)
        self._message.value += ' · Rule confirmed.'
        self._refresh()

    def _apply_to_others(self, _button) -> None:
        """Apply the active rule to every filter for the source."""
        rule = self._rule()
        self._sources.set_time_binning(rule)
        for band in self._bands:
            self._sources.set_time_binning(None, filter_name=band)
        self.value = rule
        self._message.value += ' · Applied to every filter.'
        self._refresh()

    def _load_filter(self, _change=None) -> None:
        """Load the selected filter's stored rule into the editor."""
        band = self._filter.value
        stored = (self._sources.get_time_binning(filter_name=band)
                  if band is not None else self._sources.get_time_binning())
        spec = stored or TimeBinning.per_exposure()
        self._loading = True
        try:
            self._mode.value = spec.mode
            if spec.width is not None:
                self._width.value = spec.width.to_value(u.s)
            if spec.origin is not None:
                self._anchor.value = _timestamp(spec.origin)
            self._intervals.value = (
                '\n'.join(f'{_timestamp(start)}, {_timestamp(end)}'
                          for start, end in zip(spec.starts, spec.ends))
                if spec.mode == 'intervals' else '')
        finally:
            self._loading = False
        self._refresh()
