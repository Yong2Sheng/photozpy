"""Connect occupied light curve bins to reviewed aperture measurements."""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import multiprocessing
from numbers import Integral
from pathlib import Path
import signal
from typing import TYPE_CHECKING

import astropy.units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import ImageFileCollection
import numpy as np
from tqdm.auto import tqdm

from ..calibration._calibration_io import check_destinations, exposure
from ..calibration.combine import Combine
from ..photometry._aperture_measurements import run_aperture_photometry
from ..photometry.photometry import Photometry
from ..photometry.regions import PhotometryRegionCollection, PhotometryRegions

if TYPE_CHECKING:
    from ..sources import Sources
    from ._planning import LightCurvePlan


def _key(row):
    """Identify a bin by observation field, source, filter, and bin number."""
    return (str(row['field_name']), str(row['source_name']), str(row['filter']), int(row['bin_id']))


def _occupied(plan: LightCurvePlan) -> dict:
    """Map occupied bin keys to the paths of their member exposures."""
    paths = {int(row['exposure_id']): Path(row['path']).resolve() for row in plan.exposures}
    memberships = defaultdict(list)
    for row in plan.membership:
        if not np.ma.is_masked(row['bin_id']):
            memberships[_key(row)].append(paths[int(row['exposure_id'])])
    occupied = {}
    for row in plan.groups:
        key = _key(row)
        members = memberships[key]
        if key in occupied or len(set(members)) != len(members) or len(members) != row['n_exposures']:
            raise ValueError(f'Inconsistent membership for light curve bin {key!r}.')
        occupied[key] = members
    if not occupied:
        raise ValueError('The light curve plan has no occupied bins.')
    return occupied


def _image_path(root: Path, key: tuple, members: list[Path]) -> Path:
    """Return the input path for a single exposure or a deterministic stack path."""
    if len(members) == 1:
        return members[0]
    digest = sha256('\0'.join([*map(str, key), *map(str, members)]).encode()).hexdigest()[:20]
    return root / 'light_curve' / f'Master_bin_{key[3]:06d}_{digest}.fits'


def _photometric_scale(header: fits.Header, path: Path) -> tuple[float, str, float]:
    """Read and validate the magnitude zero point, system, and exposure time."""
    try:
        zero_point = float(header['MAGZP'])
        system = str(header['MAGSYS']).strip()
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError(f'{path.name}: require valid MAGZP and MAGSYS in the FITS header.') from exc
    if not np.isfinite(zero_point) or system not in ('AB', 'Vega'):
        raise ValueError(f'{path.name}: require finite MAGZP and MAGSYS of AB or Vega.')
    return zero_point, system, exposure(header, path)


def _validated_inputs(occupied, sources: Sources, root: Path):
    """Check the bin inputs and return the validated photometric scale for each bin."""
    headers = {}
    scales = {}
    references = defaultdict(set)
    stacked_fields = {key[0] for key, paths in occupied.items() if len(paths) > 1}
    for (field, source, band, _), members in occupied.items():
        info = sources.get_info(source, field_name=field)
        if info.source_role != 'science':
            raise ValueError(f'{source!r} is not a science source.')
        for path in members:
            if not path.is_relative_to(root):
                raise ValueError(f'{path.name}: planned exposure is outside the analysis root.')
            if path not in headers:
                headers[path] = fits.getheader(path)
            header = headers[path]
            if (header.get('IMTYPE') != 'Light' or header.get('FIELD') != field
                    or info.observation_field.telescope.resolve_filter_alias(header['FILTER']) != band):
                raise ValueError(f'{path.name}: Light FIELD/FILTER does not match its planned bin.')
            scale = _photometric_scale(header, path)
            if scales.setdefault((field, band), scale) != scale:
                raise ValueError(f'{path.name}: inconsistent MAGZP, MAGSYS or EXPTIME within {field!r}, {band!r}.')
            if field in stacked_fields:
                if (header.get('ALIGN') not in ('Reference', 'Registered')
                        or not header.get('REGREF') or not header.get('REFHASH')):
                    raise ValueError(f'{path.name}: register all exposures on the field grid before stacking.')
                references[field].add((header['REGREF'], header['REFHASH']))
    for field, grid in references.items():
        if len(grid) != 1:
            raise ValueError(f'{field!r}: bins use different registration references.')
    return scales


def prepare_bin_images(plan: LightCurvePlan, sources: Sources, *, root: Path, overwrite: bool):
    """Validate exposures and write one stack for each bin with multiple members."""
    root = root.expanduser().resolve()
    occupied = _occupied(plan)
    _validated_inputs(occupied, sources, root)
    images = {key: _image_path(root, key, members).resolve() for key, members in occupied.items()}
    if any(not path.is_relative_to(root) for path in images.values()):
        raise ValueError('A bin output path escapes the analysis root.')
    stacks = {key: members for key, members in occupied.items() if len(members) > 1}
    check_destinations([images[key] for key in stacks], overwrite)
    for members in stacks.values():
        Combine._validate_inputs(members)
        Combine._validate_registration(members)
    for key, members in stacks.items():
        field, _, band, _ = key
        Combine._write_light_bin(members, images[key], field=field, band=band, overwrite=overwrite)
    # With a location, CCDProc strips paths to basenames in its filter summary.
    # Keep full filenames so a collection can span exposure and stack directories.
    return ImageFileCollection(filenames=[str(path) for path in dict.fromkeys(images.values())])


def _initialize_region_worker() -> None:
    """Let the parent handle interrupts while workers finish publishing files."""
    signal.signal(signal.SIGINT, signal.SIG_IGN)


def prepare_regions(
    plan: LightCurvePlan, sources: Sources, *, root: Path, overwrite: bool, workers: int = 1,
) -> PhotometryRegionCollection:
    """Generate aperture and background files for the occupied bins."""
    if isinstance(workers, bool) or not isinstance(workers, Integral) or workers < 1:
        raise ValueError('workers must be a positive integer.')

    root = root.expanduser().resolve()
    occupied = _occupied(plan)
    scales = _validated_inputs(occupied, sources, root)
    destinations, inputs = [], []
    for key, members in occupied.items():
        field, source, band, bin_id = key
        image = _image_path(root, key, members)
        header = _bin_header(image, members, scales[(field, band)])
        if not WCS(header).has_celestial:
            raise ValueError(f'{image.name}: solve the celestial WCS before generating regions.')
        if not np.isfinite(width := float(header.get('FWHM', np.nan))) or width <= 0:
            raise ValueError(f'{image.name}: measure FWHM before generating regions.')
        source_selection = sources.for_field(field)[source]
        session, region_sources = PhotometryRegions._prepare_generation(
            image, source_selection, root=root, bin_id=bin_id, box_size=25, header=header,
        )
        destinations.extend((
            session.aperture_path, session.background_path, session._resolve(session.manifest_path),
        ))
        inputs.append((session, region_sources))
    check_destinations(destinations, overwrite)

    with tqdm(total=len(inputs), desc='Generating regions', unit='bin') as progress:
        if workers == 1 or len(inputs) == 1:
            sessions = []
            for session, region_sources in inputs:
                sessions.append(session._generate_regions(region_sources, overwrite=overwrite))
                progress.update()
        else:
            executor = ProcessPoolExecutor(
                max_workers=min(int(workers), len(inputs)),
                mp_context=multiprocessing.get_context('spawn'),
                initializer=_initialize_region_worker,
            )
            try:
                pending = {
                    executor.submit(session._generate_regions, region_sources, overwrite=overwrite): index
                    for index, (session, region_sources) in enumerate(inputs)
                }
                completed = {}
                for future in as_completed(pending):
                    completed[pending[future]] = future.result()
                    progress.update()
                sessions = [completed[index] for index in range(len(inputs))]
            finally:
                executor.shutdown(wait=True, cancel_futures=True)

    return PhotometryRegionCollection(sessions)


def _bin_header(image, members, scale):
    """Check the bin image's provenance and photometric scale and return its header."""
    if not image.is_file() and len(members) > 1:
        raise FileNotFoundError(f'{image.name}: run prepare_bin_images() before generating regions.')
    header = fits.getheader(image)
    if len(members) > 1 and (header.get('IMTYPE') != 'Master Light' or header.get('NCOMBINE') != len(members)):
        raise ValueError(f'{image.name}: expected the planned multi-frame stack.')
    if _photometric_scale(header, image) != scale:
        raise ValueError(f'{image.name}: FITS calibration differs from the bin exposures.')
    return header


def measure_photometry(
    plan: LightCurvePlan, sources: Sources, regions: PhotometryRegionCollection | None, *,
    root: Path | None, require_review: bool,
):
    """Measure saved regions and return calibrated long-form light-curve photometry."""
    if regions is None:
        if root is None:
            raise ValueError('Supply root to load saved bin regions, or pass a region collection.')
        root = root.expanduser().resolve()
    else:
        if root is not None:
            raise ValueError('Supply either root or a region collection.')
        if not isinstance(regions, PhotometryRegionCollection) or not regions.sessions:
            raise ValueError('Supply the region collection generated for the planned bins.')
        root = regions.sessions[0].root

    occupied = _occupied(plan)
    scales = _validated_inputs(occupied, sources, root)
    expected = {key: _image_path(root, key, members).resolve() for key, members in occupied.items()}
    if regions is None:
        sessions = []
        for key, image in expected.items():
            field, source, band, bin_id = key
            header = _bin_header(image, occupied[key], scales[(field, band)])
            _, _, manifest = PhotometryRegions._bin_region_paths(
                Path('.'), header, sources.for_field(field)[source], bin_id,
            )
            try:
                sessions.append(PhotometryRegions.load(root, manifest))
            except FileNotFoundError as exc:
                raise FileNotFoundError(
                    f'Missing saved regions for bin {key!r}: {exc.filename or exc}. '
                    'Run prepare_regions() and review the regions before measuring this plan.'
                ) from exc
    else:
        sessions = [PhotometryRegions.load(session.root, session.manifest_path) for session in regions.sessions]

    paths_by_bin = {}
    for session in sessions:
        records = session.records
        if session.root != root or session.bin_id is None or len(records) != 1:
            raise ValueError('Each bin region must identify one science source in the analysis root.')
        record = records[0]
        key = (record['field_name'], record['source_id'], session.filter_name, session.bin_id)
        if key in paths_by_bin or expected.get(key) != session.image_path:
            raise ValueError(f'Region does not match the occupied bin {key!r}.')
        if regions is not None:
            _bin_header(session.image_path, occupied[key], scales[(key[0], key[2])])
        paths_by_bin[key] = session.image_path
    if paths_by_bin.keys() != expected.keys():
        raise ValueError('Region collection does not cover all occupied bins in the plan.')

    filenames = [str(path) for path in dict.fromkeys(paths_by_bin.values())]
    images = ImageFileCollection(filenames=filenames)
    table = run_aperture_photometry(
        Photometry(images), sources, PhotometryRegionCollection(sessions), bkg_clip_sigma=3,
        src_detection_sigma=3, hdu=0, require_review=require_review, time_series=True,
    )
    offsets = {
        (str(row['field']), str(row['source_id']), str(row['filter']), int(row['bin_id'])): index
        for index, row in enumerate(table)
    }
    keys = [_key(row) for row in plan.groups]
    table = table[[offsets[key] for key in keys]]
    table['time'] = plan.groups['time']
    table['n_exposures'] = plan.groups['n_exposures']
    table['exptime_sum'] = plan.groups['exptime_sum']
    table['zero_point'] = [scales[(field, band)][0] for field, _, band, _ in keys] * u.mag
    table['magnitude_system'] = [scales[(field, band)][1] for field, _, band, _ in keys]
    table['magnitude'] = table['mag_inst'] + table['zero_point']
    table['magnitude_error'] = table['mag_inst_error']
    table.meta.pop('magnitude_system', None)
    return table
