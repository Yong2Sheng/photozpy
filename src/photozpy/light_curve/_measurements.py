"""Connect occupied light curve bins to reviewed aperture measurements."""

from __future__ import annotations

from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING

import astropy.units as u
from astropy.io import fits
from astropy.wcs import WCS
from ccdproc import ImageFileCollection
import numpy as np

from ..calibration._calibration_io import check_destinations, exposure
from ..calibration.combine import Combine
from ..photometry._aperture_measurements import run_aperture_photometry
from ..photometry.photometry import Photometry
from ..photometry.regions import PhotometryRegionCollection, PhotometryRegions

if TYPE_CHECKING:
    from ..sources import Sources
    from ._planning import LightCurvePlan


def _key(row):
    return (str(row['field_name']), str(row['source_name']), str(row['filter']), int(row['bin_id']))


def _occupied(plan: LightCurvePlan) -> dict:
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
    if len(members) == 1:
        return members[0]
    digest = sha256('\0'.join([*map(str, key), *map(str, members)]).encode()).hexdigest()[:20]
    return root / 'light_curve' / f'Master_bin_{key[3]:06d}_{digest}.fits'


def _photometric_scale(header: fits.Header, path: Path) -> tuple[float, str, float]:
    try:
        zero_point = float(header['MAGZP'])
        system = str(header['MAGSYS']).strip()
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError(f'{path.name}: require valid MAGZP and MAGSYS in the FITS header.') from exc
    if not np.isfinite(zero_point) or system not in ('AB', 'Vega'):
        raise ValueError(f'{path.name}: require finite MAGZP and MAGSYS of AB or Vega.')
    return zero_point, system, exposure(header, path)


def _validated_inputs(occupied, sources: Sources, root: Path):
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


def prepare_photometry(plan: LightCurvePlan, sources: Sources, *, root: Path, overwrite: bool):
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
        destinations.extend(path.resolve() for path in PhotometryRegions._bin_region_paths(root, header, source_selection, bin_id))
        inputs.append((image, source_selection, bin_id))
    if any(not path.is_relative_to(root) for path in destinations):
        raise ValueError('A region output path escapes the analysis root.')
    check_destinations(destinations, overwrite)

    return PhotometryRegionCollection([
        PhotometryRegions.generate(image, source_selection, root=root, bin_id=bin_id, box_size=25, overwrite=overwrite)
        for image, source_selection, bin_id in inputs
    ])


def _bin_header(image, members, scale):
    if not image.is_file() and len(members) > 1:
        raise FileNotFoundError(f'{image.name}: run prepare_bin_images() before generating regions.')
    header = fits.getheader(image)
    if len(members) > 1 and (header.get('IMTYPE') != 'Master Light' or header.get('NCOMBINE') != len(members)):
        raise ValueError(f'{image.name}: expected the planned multi-frame stack.')
    if _photometric_scale(header, image) != scale:
        raise ValueError(f'{image.name}: FITS calibration differs from the bin exposures.')
    return header


def measure_photometry(plan: LightCurvePlan, sources: Sources, regions: PhotometryRegionCollection,
                       *, require_review: bool):
    if not isinstance(regions, PhotometryRegionCollection) or not regions.sessions:
        raise ValueError('Supply the region collection generated for the planned bins.')
    root = regions.sessions[0].root
    occupied = _occupied(plan)
    scales = _validated_inputs(occupied, sources, root)
    expected = {key: _image_path(root, key, members).resolve() for key, members in occupied.items()}
    paths_by_bin = {}
    for supplied in regions.sessions:
        session = PhotometryRegions.load(supplied.root, supplied.manifest_path)
        records = session.records
        if supplied.root != root or session.bin_id is None or len(records) != 1:
            raise ValueError('Each bin region must identify one science source in the analysis root.')
        record = records[0]
        key = (record['field_name'], record['source_id'], session.filter_name, session.bin_id)
        if key in paths_by_bin or expected.get(key) != session.image_path:
            raise ValueError(f'Region does not match the occupied bin {key!r}.')
        _bin_header(session.image_path, occupied[key], scales[(key[0], key[2])])
        paths_by_bin[key] = session.image_path
    if paths_by_bin.keys() != expected.keys():
        raise ValueError('Region collection does not cover all occupied bins in the plan.')

    filenames = [str(path) for path in dict.fromkeys(paths_by_bin.values())]
    images = ImageFileCollection(filenames=filenames)
    table = run_aperture_photometry(
        Photometry(images), sources, regions, bkg_clip_sigma=3,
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
