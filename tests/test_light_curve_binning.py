"""Protect source-specific selection and time behavior of light curve plans."""

from dataclasses import replace
import json

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from ccdproc import ImageFileCollection
import pytest

from photozpy.collections import ImageCollectionGroup
from photozpy.light_curve import LightCurvePlan, TimeBinning
from photozpy.sources import ObservationField, SourceInfo, Sources
from photozpy.telescope import VIRT


@pytest.fixture
def target():
    coordinate = SkyCoord(0, 0, unit='deg')
    field = ObservationField(field_name='field', telescope=VIRT, nominal_pointing=coordinate)
    return Sources(SourceInfo(source_name='target', source_role='science',
                              source_coordinate=coordinate, observation_field=field))


@pytest.fixture
def origin():
    return Time('2026-05-03T01:00:00', scale='utc', precision=9)


def write_exposure(path, midpoint, *, band='R', **overrides):
    start = midpoint - 1 * u.s
    header = fits.Header({'IMTYPE': 'Light', 'FIELD': 'field', 'FILTER': band, 'EXPTIME': 2,
                          'DATE-OBS': start.isot, 'TIMESYS': 'UTC'})
    for name, value in overrides.items():
        if value is None:
            del header[name]
        else:
            header[name] = value
    fits.PrimaryHDU(header=header).writeto(path)


def test_one_selection_supports_independent_source_rules_and_multiple_filters(tmp_path, target, origin):
    other = Sources(replace(target.source_info, source_name='other'))
    targets = Sources.combine(target, other)
    spec = TimeBinning.fixed(10 * u.s, origin=origin)
    targets.set_time_binning(spec, source_name='target')
    assert target.get_time_binning() is spec

    second_dir = tmp_path / 'second'
    second_dir.mkdir()
    write_exposure(tmp_path / 'same.fits', origin + 1 * u.s)
    write_exposure(tmp_path / 'reject.fits', origin + 5 * u.s)
    write_exposure(tmp_path / 'standard.fits', origin, FIELD='standard')
    write_exposure(second_dir / 'same.fits', origin + 1 * u.s, band='Bessel_V')
    first = ImageFileCollection(tmp_path, filenames=['same.fits', 'standard.fits'])
    group = ImageCollectionGroup.from_collections([first, ImageFileCollection(second_dir)])

    plan = LightCurvePlan.plan_light_curve(group, sources=targets)
    assert isinstance(plan, LightCurvePlan)

    assert sorted(plan.exposures['path']) == sorted(str(d / 'same.fits') for d in (tmp_path, second_dir))
    # Bins are per filter now: one window per band, each numbered from zero.
    assert list(plan.summary['n_bins']) == [2, 2]
    assert list(plan.summary['n_groups']) == [2, 2]
    assert list(plan.membership['bin_id']) == [0, 0, 0, 0]
    assert list(plan.membership['filter']) == ['Bessel_R', 'Bessel_V', 'Bessel_R', 'Bessel_V']
    assert list(plan.bins['filter']) == ['Bessel_R', 'Bessel_V', 'Bessel_R', 'Bessel_V']
    assert set(plan.groups['filter']) == {'Bessel_R', 'Bessel_V'}
    assert other.get_time_binning() is None


def test_each_filter_keeps_its_own_rule(tmp_path, target, origin):
    write_exposure(tmp_path / 'r0.fits', origin, band='Bessel_R')
    write_exposure(tmp_path / 'r1.fits', origin + 10 * u.s, band='Bessel_R')
    write_exposure(tmp_path / 'v0.fits', origin + 4 * u.s, band='Bessel_V')
    target.set_time_binning(TimeBinning.fixed(10 * u.s, origin=origin))
    target.set_time_binning(TimeBinning.fixed(30 * u.s, origin=origin), filter_name='Bessel_V')

    plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)

    shared = target.get_time_binning()
    assert (shared.mode, shared.width) == ('fixed', 10 * u.s)
    assert target.get_time_binning(filter_name='Bessel_V').width == 30 * u.s

    bins = plan.bins
    assert list(bins['filter']) == ['Bessel_R', 'Bessel_R', 'Bessel_V']
    assert list(bins['bin_id']) == [0, 1, 0]
    assert list(bins['n_exposures']) == [1, 1, 1]

    target.set_time_binning(None, filter_name='Bessel_V')
    assert target.get_time_binning(filter_name='Bessel_V').width == 10 * u.s


def test_fixed_grid_exact_edges_and_sparse_negative_indices(tmp_path, target, origin):
    for name, offset in [('first', -0.000001), ('origin', 0), ('next', 10), ('later', 60)]:
        write_exposure(tmp_path / f'{name}.fits', origin + offset * u.s)
    target.set_time_binning(TimeBinning.fixed(10 * u.s, origin=origin))

    plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)

    assert list(plan.membership['bin_id']) == [-1, 0, 1, 6]
    assert all(plan.membership['crosses_boundary'])
    assert plan.summary['n_empty'][0] == 4
    assert plan.groups['gap'][-1].to_value(u.s) == pytest.approx(50)


def test_manual_intervals_keep_gaps_and_roundtrip_times(tmp_path, target, origin):
    for index, offset in enumerate([1, 5, 10, 21]):
        write_exposure(tmp_path / f'{index}.fits', origin + offset * u.s)
    target.set_time_binning(TimeBinning.intervals(
        starts=origin + [20, 5, 0, 40] * u.s,
        ends=origin + [22, 7, 5, 42] * u.s,
    ))
    plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)
    assert list(plan.bins['n_exposures']) == [1, 1, 1, 0]
    assert plan.summary['n_unassigned'][0] == 1
    assert plan.summary['n_empty'][0] == 1
    assert list(plan.membership['crosses_boundary']) == [False, True, False, False]

    destination = tmp_path / 'saved'
    plan.write(destination)
    saved = LightCurvePlan.read(destination)
    assert list(saved.membership['bin_id'].mask) == [False, False, True, False]
    assert list(saved.membership['bin_id'].compressed()) == [0, 1, 2]
    assert all(saved.exposures['midpoint'] == plan.exposures['midpoint'])
    assert all(saved.groups['time'] == plan.groups['time'])
    with pytest.raises(FileExistsError):
        plan.write(destination)


def test_requires_declared_or_explicit_timescale_and_checks_mjd(tmp_path, target, origin):
    write_exposure(tmp_path / 'missing_scale.fits', origin, TIMESYS=None)
    write_exposure(tmp_path / 'mjd_only.fits', origin, **{'DATE-OBS': None, 'MJD-OBS': (origin - 1 * u.s).mjd})
    write_exposure(tmp_path / 'conflict.fits', origin, **{'MJD-OBS': (origin + 20 * u.s).mjd})
    good = ImageFileCollection(tmp_path, filenames=['missing_scale.fits', 'mjd_only.fits'])
    with pytest.raises(ValueError, match='TIMESYS'):
        LightCurvePlan.plan_light_curve(good, sources=target)
    plan = LightCurvePlan.plan_light_curve(good, sources=target, default_time_scale='utc')
    assert all(plan.exposures['midpoint'].isclose(origin, atol=1 * u.us))
    conflict = ImageFileCollection(tmp_path, filenames=['conflict.fits'])
    with pytest.raises(ValueError, match='disagree'):
        LightCurvePlan.plan_light_curve(conflict, sources=target)


@pytest.mark.parametrize('mjd_card', [
    '61396.98073483',
    '61396.980734830',
    '6.139698073483E+04',
])
def test_rounded_mjd_preserves_precise_date_obs(tmp_path, target, mjd_card):
    start = Time('2026-12-22T23:32:15.489275', scale='utc', precision=6)
    path = tmp_path / 'rounded.fits'
    write_exposure(path, start + 1 * u.s)
    with fits.open(path, mode='update') as hdul:
        hdul[0].header.append(fits.Card.fromstring(f'MJD-OBS = {mjd_card:>20}'))

    plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)

    assert plan.exposures['midpoint'][0].isclose(start + 1 * u.s, atol=1 * u.ns)


@pytest.mark.parametrize('mjd_card', ['61396.98073490', '61396'])
def test_mjd_rounding_does_not_hide_a_real_discrepancy(tmp_path, target, mjd_card):
    start = Time('2026-12-22T23:32:15.489275', scale='utc', precision=6)
    path = tmp_path / 'conflict.fits'
    write_exposure(path, start + 1 * u.s)
    with fits.open(path, mode='update') as hdul:
        hdul[0].header.append(fits.Card.fromstring(f'MJD-OBS = {mjd_card:>20}'))

    with pytest.raises(ValueError, match='disagree'):
        LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)


def test_fixed_durations_are_elapsed_time_across_a_leap_second(tmp_path, target):
    epoch = Time('2016-12-31T23:59:59', scale='utc', precision=9)
    write_exposure(tmp_path / 'leap.fits', epoch + 1 * u.s)
    write_exposure(tmp_path / 'next.fits', epoch + 2 * u.s)
    target.set_time_binning(TimeBinning.fixed(2 * u.s, origin=epoch))

    plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)

    assert list(plan.membership['bin_id']) == [0, 1]
    assert plan.exposures['midpoint'][0].isot.startswith('2016-12-31T23:59:60')


def test_editor_confirms_one_rule_and_reuses_the_same_planner(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    matplotlib = pytest.importorskip('matplotlib')
    with matplotlib.rc_context({'backend': 'Agg'}):
        write_exposure(tmp_path / 'one.fits', origin + 123.456789 * u.us)
        images = ImageFileCollection(tmp_path)
        editor = LightCurvePlan.edit_time_binning(images, sources=target)
        assert editor.value is None
        assert bytes(editor._image.value).startswith(b'\x89PNG')
        assert editor._image.layout.display != 'none'
        if editor._canvas_slot is not None:
            assert editor._canvas_slot.layout.visibility == 'hidden'
            editor._canvas_initialized(editor._figure.canvas, {'type': 'initialized'}, [])
            assert editor._image.layout.display == 'none'
            assert editor._canvas_slot.layout.visibility == 'visible'
        assert len(editor._bin.options) == 1
        assert '1 exposure(s)' in editor._detail.value
        editor._mode.value = 'intervals'
        assert editor._confirm.disabled
        editor._on_span(-5, 5)
        interval = editor._intervals.value
        editor._on_span(-5, 5)
        assert editor._intervals.value == interval
        assert 'already in the list' in editor._message.value
        editor._on_span(-4, 4)
        assert editor._intervals.value == interval
        assert 'must not overlap' in editor._message.value
        editor._confirm.click()

        assert editor.value.mode == 'intervals'
        # "Use this rule" stores the rule itself; All filters writes the default.
        assert target.get_time_binning() is editor.value
        plan = LightCurvePlan.plan_light_curve(images, sources=target)
        assert list(plan.bins['n_exposures']) == [1]
        assert not plan.membership['crosses_boundary'][0]


def test_editor_bin_click_changes_selection_but_exposure_row_does_not(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    from matplotlib import pyplot as plt
    from matplotlib.backend_bases import MouseEvent

    previous_backend = plt.get_backend()
    plt.switch_backend('Agg')
    try:
        for i in range(3):
            write_exposure(tmp_path / f'{i}.fits', origin + (20 * i) * u.s)
        editor = LightCurvePlan.edit_time_binning(ImageFileCollection(tmp_path), sources=target)
        canvas = editor._figure.canvas
        canvas.draw()

        width, height = editor._figure.get_size_inches()
        editor._height.value = 2.85
        assert list(editor._figure.get_size_inches()) == [width, 2.85]
        assert editor._figure.get_figheight() > height
        editor._chart_width.value = 1600
        assert list(editor._figure.get_size_inches()) == [16, 2.85]
        assert editor._chart.layout.width == '1600px'
        canvas.draw()

        for offset, level, expected_bin in [(20, 1.4, 0), (20, .3, 1), (40, .3, 2)]:
            x, y = editor._ax.transData.transform((offset, level))
            event = MouseEvent('button_press_event', canvas, x, y, button=1)
            canvas.callbacks.process(event.name, event)
            assert editor._bin.value == ('Bessel_R', expected_bin)

        assert 'since previous bin' in editor._detail.value
        assert [tick.get_text() for tick in editor._ax.get_yticklabels()] == [
            'Bessel_R', '1 frame/bin', '0 frames/bin']
    finally:
        plt.switch_backend(previous_backend)


def test_widget_mouse_drag_adds_only_selected_exposures(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    from matplotlib.backend_bases import MouseEvent

    for i in range(5):
        write_exposure(tmp_path / f'{i}.fits', origin + (10 * i) * u.s)
    images = ImageFileCollection(tmp_path)
    editor = LightCurvePlan.edit_time_binning(images, sources=target)
    editor._mode.value = 'intervals'
    canvas = editor._figure.canvas
    canvas.draw()
    for left, right in [(5, 25), (35, 41)]:
        for kind, offset in [('button_press_event', left), ('motion_notify_event', right),
                             ('button_release_event', right)]:
            x, y = editor._ax.transData.transform((offset, 1.4))
            event = MouseEvent(kind, canvas, x, y, button=1)
            canvas.callbacks.process(kind, event)
        canvas.draw()
    editor._confirm.click()
    target.set_time_binning(editor.value)

    plan = LightCurvePlan.plan_light_curve(images, sources=target)
    assert list(plan.bins['n_exposures']) == [2, 1]
    assert plan.summary['n_unassigned'][0] == 2


def test_editor_imports_browser_intervals_without_live_canvas(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')

    for i in range(5):
        write_exposure(tmp_path / f'{i}.fits', origin + (10 * i) * u.s)
    images = ImageFileCollection(tmp_path)
    editor = LightCurvePlan.edit_time_binning(images, sources=target)
    editor._mode.value = 'intervals'
    assert editor._browser_brush.layout.display != 'none'
    assert editor._brush_upload.layout.display != 'none'
    assert 'Manual binning timeline' in editor._browser_brush.value
    browser_chart = editor._browser_brush.value
    editor._chart_width.value = 2200
    assert editor._chart.layout.width == '2200px'
    assert editor._browser_brush.value == browser_chart

    def upload(timeline):
        content = json.dumps({'timeline': timeline, 'intervals': [[5, 25], [35, 41]]})
        editor._import_brush({'new': [{'content': memoryview(content.encode())}]})

    upload('different timeline')
    assert 'different exposure timeline' in editor._message.value
    assert editor._confirm.disabled
    upload(editor._brush_id)
    assert not editor._confirm.disabled
    editor._confirm.click()
    target.set_time_binning(editor.value)

    plan = LightCurvePlan.plan_light_curve(images, sources=target)
    assert list(plan.bins['n_exposures']) == [2, 1]
    assert plan.summary['n_unassigned'][0] == 2


def test_plan_class_is_the_only_public_entry_point(tmp_path, target, origin):
    matplotlib = pytest.importorskip('matplotlib')
    import photozpy.light_curve as module

    assert sorted(module.__all__) == ['LightCurvePlan', 'TimeBinning']
    for removed in ('plan_light_curve', 'edit_time_binning', 'preview_light_curve_plan'):
        assert not hasattr(module, removed), f'{removed} must live on LightCurvePlan'

    with matplotlib.rc_context({'backend': 'Agg'}):
        write_exposure(tmp_path / 'one.fits', origin)
        plan = LightCurvePlan.plan_light_curve(ImageFileCollection(tmp_path), sources=target)
        assert len(plan.preview().axes) == len(plan.summary) == 1


def test_fit_width_fills_the_cell_without_a_scrollbar(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    write_exposure(tmp_path / 'one.fits', origin)
    editor = LightCurvePlan.edit_time_binning(ImageFileCollection(tmp_path), sources=target)

    assert editor._chart_width.value == 'fit'
    assert editor._chart.layout.width == '100%'
    assert editor._chart_scroll.layout.overflow == 'visible'
    if editor._canvas is not None:
        assert editor._canvas.resizable

    editor._chart_width.value = 1200
    assert editor._chart.layout.width == '1200px'
    assert editor._chart_scroll.layout.overflow == 'auto hidden'


def test_manual_intervals_show_a_crosshair_cursor(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    write_exposure(tmp_path / 'one.fits', origin)
    editor = LightCurvePlan.edit_time_binning(ImageFileCollection(tmp_path), sources=target)

    assert 'crosshair' in editor.widget.children[0].value
    assert not editor._brush_cursor
    editor._mode.value = 'intervals'
    assert editor._brush_cursor
    assert 'photozpy-brushing' in editor.widget._dom_classes
    editor._mode.value = 'per_exposure'
    assert not editor._brush_cursor
    assert 'photozpy-brushing' not in editor.widget._dom_classes


def test_filter_selector_writes_a_per_filter_override(tmp_path, target, origin):
    pytest.importorskip('ipywidgets')
    write_exposure(tmp_path / 'r.fits', origin + 5 * u.s, band='Bessel_R')
    write_exposure(tmp_path / 'v.fits', origin + 5 * u.s, band='Bessel_V')
    editor = LightCurvePlan.edit_time_binning(ImageFileCollection(tmp_path), sources=target)

    editor._filter.value = 'Bessel_V'
    editor._mode.value = 'fixed'
    editor._width.value = 30
    editor._confirm.click()

    assert target.get_time_binning() is None
    assert target.get_time_binning(filter_name='Bessel_V').width == 30 * u.s

    editor._apply.click()
    shared = target.get_time_binning()
    assert shared is not None and shared.width == 30 * u.s
    assert target.get_time_binning(filter_name='Bessel_V') is shared
