"""Build a source-specific light curve plan from selected FITS headers."""

from __future__ import annotations

from bisect import bisect_right
from dataclasses import dataclass, fields
from decimal import Decimal, ROUND_FLOOR
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING

import astropy.units as u
from astropy.io import fits
from astropy.table import MaskedColumn, QTable
from astropy.time import Time, TimeDelta
import numpy as np

from ..calibration._calibration_io import ImageInput, children, exposure, paths
from ..sources import Sources
from ._binning import TimeBinning

if TYPE_CHECKING:
    from ..photometry.regions import PhotometryRegionCollection
    from ._preview import TimeBinningEditor


# Allow for roundoff when the same edge is reached from independent Time inputs.
_EDGE_ATOL = 0.1 * u.ns
_SCHEMA = 2


@dataclass(frozen=True, slots=True)
class LightCurvePlan:
    """Header-only plan with files, memberships, windows, groups and totals.

    ``exposure_id`` joins exposures to memberships, and each bin is scoped to
    its field and source. Unassigned memberships have masked bin IDs. Manual
    windows include explicit empty bins. Fixed grids store occupied bins and
    count intervening empty windows in ``summary``.
    """

    exposures: QTable
    membership: QTable
    bins: QTable
    groups: QTable
    summary: QTable

    @classmethod
    def plan_light_curve(
        cls, images: ImageInput, *, sources: Sources, default_time_scale: str | None = None,
    ) -> LightCurvePlan:
        """Build a plan from the selected exposures and each source's binning rule.

        Use FITS headers to identify candidate Light exposures by field and filter.
        DATE-OBS and MJD-OBS are exposure start times. Supply
        ``default_time_scale`` if the time scale is known and TIMESYS is absent.
        """
        exposures = _read_exposures(images, sources, default_time_scale)
        return _build_plan(exposures, sources, plan_type=cls)

    @classmethod
    def edit_time_binning(
        cls, images: ImageInput, *, sources: Sources, default_time_scale: str | None = None,
    ) -> TimeBinningEditor:
        """Open the notebook editor for one source's binning rule.

        Display ``editor.widget`` and click **Use this rule** to store the rule
        on the source, using the filter selection shown in the editor.
        The editor previews rules with this same class, so a confirmed rule and
        the final plan cannot diverge. If the canvas cannot load, manual mode
        can brush the exposures offline and import all intervals in one batch.
        """
        from ._preview import TimeBinningEditor

        return TimeBinningEditor(images, sources, default_time_scale)

    def prepare_bin_images(
        self, sources: Sources, *, root: str | Path, overwrite: bool = False,
    ) -> ImageInput:
        """Select original single exposures and average multi-frame bins.

        Multi-frame bins require a common registered field grid. The returned
        collection is ready for separate plate solving and FWHM measurement.
        """
        from ._measurements import prepare_bin_images

        return prepare_bin_images(self, sources, root=Path(root), overwrite=overwrite)

    def prepare_regions(
        self, sources: Sources, *, root: str | Path, overwrite: bool = False, workers: int = 1,
    ) -> PhotometryRegionCollection:
        """Write a target aperture and background annulus for each occupied bin.

        Generate DS9 region files and a review manifest under
        ``root/photometry/regions/``. Use the WCS and FWHM of the original
        exposure for a single-frame bin or of the stack from
        ``prepare_bin_images`` for a multi-frame bin. Set ``workers`` to a
        positive integer to control concurrent bin processing (default 1).
        The progress bar counts completed bins, and the returned collection
        follows plan order. Completed files remain if the batch is interrupted.
        Review the collection before calling ``measure_photometry``.
        """
        from ._measurements import prepare_regions

        return prepare_regions(self, sources, root=Path(root), overwrite=overwrite, workers=workers)

    def measure_photometry(
        self, sources: Sources, regions: PhotometryRegionCollection | None = None, *,
        root: str | Path | None = None, require_review: bool = True,
    ) -> QTable:
        """Return one timestamped measurement per occupied bin using FITS zero points.

        Pass ``root`` to reuse regions saved in the analysis directory, or
        pass an existing region collection. Saved review decisions are used
        in both cases. Region files are read without regenerating them.
        The reported error is the instrumental measurement error. Upper limits
        and rejected measurements retain their flags and status.
        """
        from ._measurements import measure_photometry

        return measure_photometry(
            self, sources, regions, root=None if root is None else Path(root),
            require_review=require_review,
        )

    def write(self, directory: str | Path) -> None:
        """Write all tables to a new directory as precision-preserving ECSV."""
        destination = Path(directory).expanduser()
        with TemporaryDirectory(prefix='.light_curve_', dir=destination.parent) as temporary:
            staging = Path(temporary)
            for column in fields(self):
                table = getattr(self, column.name).copy(copy_data=False)
                table.meta['photozpy_light_curve_schema'] = _SCHEMA
                table.write(staging / f'{column.name}.ecsv', format='ascii.ecsv',
                            serialize_method={Time: 'jd1_jd2', MaskedColumn: 'data_mask'})
            destination.mkdir()
            published = []
            try:
                for table_path in staging.iterdir():
                    published.append(table_path.rename(destination / table_path.name))
            except OSError:
                for table_path in published:
                    table_path.unlink()
                destination.rmdir()
                raise

    @classmethod
    def read(cls, directory: str | Path) -> LightCurvePlan:
        """Read a saved plan including Time columns and unassigned masks."""
        source = Path(directory).expanduser()
        tables = {}
        for column in fields(cls):
            table = QTable.read(source / f'{column.name}.ecsv', format='ascii.ecsv')
            if table.meta.pop('photozpy_light_curve_schema', None) != _SCHEMA:
                raise ValueError(f'{column.name}.ecsv: unsupported light curve plan schema.')
            tables[column.name] = table
        return cls(**tables)

    def preview(self):
        """Return a Matplotlib figure with exposure and bin timelines per source."""
        from ._preview import _figure

        return _figure(self)


@dataclass(frozen=True, slots=True)
class _Exposure:
    """Store a selected exposure's identity, time bounds, and integration time."""
    path: Path
    field: str
    band: str
    start: Time
    midpoint: Time
    end: Time
    seconds: float


def _observation_start(header: fits.Header, path: Path, fallback: str | None) -> Time:
    """Read an exposure start from DATE-OBS or MJD-OBS in the declared time scale."""
    declared = str(header.get('TIMESYS', '')).strip().lower()
    scale = declared or fallback
    if scale not in Time.SCALES or scale == 'local':
        raise ValueError(f'{path.name}: missing or unsupported TIMESYS; provide default_time_scale when absent.')
    mjd = None
    timestamp = str(header.get('DATE-OBS', '')).strip()
    try:
        start = None
        if timestamp:
            if ':' not in timestamp:
                raise ValueError('DATE-OBS is missing a time of day.')
            date_format = 'isot' if 'T' in timestamp else 'iso'
            start = Time(timestamp, format=date_format, scale=scale).tai
        if 'MJD-OBS' in header:
            mjd_value = float(header['MJD-OBS'])
            mjd = Time(mjd_value, format='mjd', scale=scale).tai
    except (TypeError, ValueError) as exc:
        raise ValueError(f'{path.name}: invalid DATE-OBS or MJD-OBS.') from exc
    if start is None and mjd is None:
        raise ValueError(f'{path.name}: missing DATE-OBS and MJD-OBS.')
    if start is None:
        return mjd
    if mjd is not None:
        fraction = timestamp.rstrip('Z').partition('.')[2]
        # FITS/WCS serialization can round MJD-OBS to fewer decimal places
        # than the original timestamp. Inspect the stored card to preserve
        # significant trailing zeros and scientific notation. Limit this
        # additional tolerance to half of 1e-8 day (0.432 ms), so coarse
        # or integer MJDs cannot hide a genuine timing discrepancy.
        mjd_card = header.cards['MJD-OBS']
        mjd_text = (str(mjd_card.value) if isinstance(mjd_card.value, str)
                    else mjd_card.image[10:].split('/', 1)[0].strip())
        exponent = Decimal(mjd_text.replace('D', 'E')).as_tuple().exponent
        mjd_rounding = 0.5 * 10.0 ** min(exponent, -8)
        tolerance = (0.5 * 10 ** -len(fraction)
                     + (mjd_rounding + abs(np.spacing(mjd_value))) * 86400) * u.s
        if not start.isclose(mjd, atol=tolerance):
            raise ValueError(f'{path.name}: DATE-OBS and MJD-OBS disagree.')
    return start


def _read_exposures(images: ImageInput, sources: Sources, fallback: str | None) -> list[_Exposure]:
    """Read eligible Light exposures and sort them by midpoint and file path."""
    if not isinstance(sources, Sources) or not len(sources):
        raise ValueError('A non-empty Sources collection is required.')
    if fallback is not None:
        if not isinstance(fallback, str) or fallback.strip().lower() not in set(Time.SCALES) - {'local'}:
            raise ValueError('default_time_scale must be a supported Astropy time scale or None.')
        fallback = fallback.strip().lower()

    telescopes = {}
    for info in sources.source_infos:
        field = info.observation_field
        if telescopes.setdefault(field.field_name, field.telescope) is not field.telescope:
            raise ValueError(f'FIELD={field.field_name!r} has conflicting Telescope instances.')

    collections = children(images)
    if any(child.ext != 0 for child in collections):
        raise ValueError('Light curve planning requires collection ext=0.')
    exposures = []
    for path in dict.fromkeys(path for child in collections for path in paths(child)):
        header = fits.getheader(path)
        if str(header.get('IMTYPE', '')).strip().casefold() != 'light':
            continue
        field = str(header.get('FIELD', ''))
        if not field.strip():
            raise ValueError(f'{path.name}: Light exposure is missing FIELD.')
        if field not in telescopes:
            continue
        band = str(header.get('FILTER', '')).strip()
        if not band:
            raise ValueError(f'{path.name}: missing FILTER.')
        try:
            band = telescopes[field].resolve_filter_alias(band)
        except ValueError as exc:
            raise ValueError(f'{path.name}: {exc}') from exc
        seconds = exposure(header, path)
        start = _observation_start(header, path, fallback)
        duration = TimeDelta(seconds, format='sec')
        exposures.append(_Exposure(path, field, band, start, start + duration / 2, start + duration, seconds))

    missing = telescopes.keys() - {item.field for item in exposures}
    if missing:
        raise ValueError(f'No selected Light exposures for FIELD: {", ".join(sorted(missing))}.')
    return sorted(exposures, key=lambda item: (item.midpoint.jd1, item.midpoint.jd2, str(item.path)))


def _before(left: Time, right: Time) -> bool:
    """Check strict time ordering within the bin-edge comparison tolerance."""
    return bool(left < right and not left.isclose(right, atol=_EDGE_ATOL))


def _assign(indices: list[int], exposures: list[_Exposure], spec: TimeBinning):
    """Assign exposure times to windows and return the bins, memberships, and window count."""
    if spec.mode == 'per_exposure':
        windows = {i: (exposures[j].start, exposures[j].end) for i, j in enumerate(indices)}
        return windows, list(windows), len(windows)

    assignments = []
    if spec.mode == 'intervals':
        starts = list(spec.starts)
        windows = dict(enumerate(zip(starts, spec.ends)))
        for j in indices:
            mid = exposures[j].midpoint
            index = bisect_right(starts, mid + _EDGE_ATOL) - 1
            assignments.append(index if index >= 0 and _before(mid, spec.ends[index]) else None)
        return windows, assignments, len(windows)

    windows = {}
    width = spec.width.to_value('sec', subfmt='decimal')
    for j in indices:
        mid = exposures[j].midpoint
        elapsed = (mid - spec.origin).to_value('sec', subfmt='decimal')
        index = int((elapsed / width).to_integral_value(rounding=ROUND_FLOOR))
        if index not in windows:
            start = spec.origin + TimeDelta(index * width, format='sec')
            end = spec.origin + TimeDelta((index + 1) * width, format='sec')
            if not _before(start, end):
                raise ValueError('The fixed width is too small to resolve distinct edges at this time.')
            windows[index] = (start, end)
        if not _before(mid, windows[index][1]):
            edge = windows[index][1]
            index += 1
            windows.setdefault(index, (edge, spec.origin + TimeDelta((index + 1) * width, format='sec')))
        assignments.append(index)
    occupied = {index: windows[index] for index in dict.fromkeys(assignments)}
    return occupied, assignments, max(occupied) - min(occupied) + 1


def _table(rows: list[tuple], schema: dict) -> QTable:
    """Build a typed QTable with UTC times, units, and masked bin IDs."""
    table = QTable()
    for index, (name, kind) in enumerate(schema.items()):
        values = [row[index] for row in rows]
        if kind is Time:
            times = Time([value.jd1 for value in values], [value.jd2 for value in values],
                         format='jd', scale='tai').utc
            times.format = 'isot'
            times.precision = 9
            table[name] = times
        elif kind is u.s:
            table[name] = np.asarray(values, dtype=float) * u.s
        elif kind is MaskedColumn:
            table[name] = MaskedColumn([0 if value is None else value for value in values],
                                       mask=[value is None for value in values], dtype='int64')
        else:
            table[name] = np.asarray(values, dtype=kind)
    return table


def _build_plan(
    exposures: list[_Exposure], sources: Sources, override: TimeBinning | None = None,
    *, override_filter: str | None = None, plan_type: type[LightCurvePlan] = LightCurvePlan,
) -> LightCurvePlan:
    """Build per-source and per-filter exposure membership and bin summary tables."""
    ids_by_band = {}
    for index, item in enumerate(exposures):
        ids_by_band.setdefault((item.field, item.band), []).append(index)
    default = TimeBinning.per_exposure()
    membership_rows, bin_rows, group_rows, summary_rows = [], [], [], []
    for source in sources:
        info = source.source_info
        key = (info.observation_field.field_name, info.source_name)
        field_name = key[0]
        # Each filter keeps its own rule and its own window numbering.
        bands = list(dict.fromkeys(item.band for item in exposures if item.field == field_name))
        modes, totals = set(), [0, 0, 0, 0, 0]
        for band in bands:
            indices = ids_by_band[(field_name, band)]
            if override is not None and (override_filter is None or override_filter == band):
                spec = override
            else:
                spec = source.get_time_binning(filter_name=band) or default
            modes.add(spec.mode)
            windows, assignments, window_count = _assign(indices, exposures, spec)
            members = {}
            unassigned = 0
            for exposure_id, index in zip(indices, assignments):
                item = exposures[exposure_id]
                crossing = False
                if index is None:
                    unassigned += 1
                else:
                    start, end = windows[index]
                    crossing = _before(item.start, start) or _before(end, item.end)
                    members.setdefault(index, []).append(item)
                membership_rows.append((*key, band, exposure_id, index, crossing))
            previous = {}
            group_count = 0
            for index, (start, end) in sorted(windows.items()):
                selected = members.get(index, ())
                bin_rows.append((*key, band, index, start, end, len(selected)))
                for sequence_band, sequence in sorted(_by_band(selected).items()):
                    start_obs = min(item.start for item in sequence)
                    end_obs = max(item.end for item in sequence)
                    exptimes = [item.seconds for item in sequence]
                    offsets = [(item.midpoint - start_obs).sec for item in sequence]
                    representative = start_obs + np.average(offsets, weights=exptimes) * u.s
                    gap = (representative - previous[sequence_band]).sec \
                        if sequence_band in previous else np.nan
                    group_rows.append((*key, index, sequence_band, len(sequence), start_obs,
                                       end_obs, representative, sum(exptimes),
                                       (end_obs - start_obs).sec, gap))
                    previous[sequence_band] = representative
                    group_count += 1
            totals[0] += len(indices)
            totals[1] += len(members)
            totals[2] += window_count - len(members)
            totals[3] += unassigned
            totals[4] += group_count
        summary_rows.append((*key, modes.pop() if len(modes) == 1 else 'mixed', *totals))

    identity = {'field_name': str, 'source_name': str}
    return plan_type(
        exposures=_table([(i, str(e.path), e.field, e.band, e.start, e.midpoint, e.end, e.seconds)
                          for i, e in enumerate(exposures)],
                         {'exposure_id': int, 'path': str, 'field_name': str, 'filter': str,
                          'start': Time, 'midpoint': Time, 'end': Time, 'exptime': u.s}),
        membership=_table(membership_rows, identity | {'filter': str, 'exposure_id': int,
                                                       'bin_id': MaskedColumn, 'crosses_boundary': bool}),
        bins=_table(bin_rows, identity | {'filter': str, 'bin_id': int, 'start': Time, 'end': Time,
                                          'n_exposures': int}),
        groups=_table(group_rows, identity | {'bin_id': int, 'filter': str, 'n_exposures': int,
                                              'first_open': Time, 'last_close': Time, 'time': Time,
                                              'exptime_sum': u.s, 'span': u.s, 'gap': u.s}),
        summary=_table(summary_rows, identity | {'mode': str, 'n_exposures': int, 'n_bins': int,
                                                 'n_empty': int, 'n_unassigned': int, 'n_groups': int}),
    )


def _by_band(selected) -> dict:
    """Group the selected exposures by filter in encounter order."""
    grouped = {}
    for item in selected:
        grouped.setdefault(item.band, []).append(item)
    return grouped
