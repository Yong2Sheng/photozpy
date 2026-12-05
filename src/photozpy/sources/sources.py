"""Associate source metadata with optional photometric measurements."""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Sequence
import csv
from dataclasses import dataclass, field
from io import StringIO
import math
from pathlib import Path
from typing import TYPE_CHECKING, Literal, Self, TypeAlias

from .filter_magnitude import FilterMagnitude
from .source_info import SourceInfo, SourceRole, VALID_SOURCE_ROLES

if TYPE_CHECKING:
    from matplotlib.figure import Figure
    from pandas import DataFrame

    from ..calibration._calibration_io import ImageInput
    from ._zero_points import _ZeroPointStatistics
    from ..light_curve import TimeBinning


MagnitudeKind: TypeAlias = Literal["instrumental", "reference", "calibrated"]
MAGNITUDE_KINDS = ("instrumental", "reference", "calibrated")
SourceKey: TypeAlias = tuple[str, str]


@dataclass(slots=True)
class _SourceRecord:
    """Hold a source's magnitude slots and default and per-filter binning rules."""
    magnitudes: dict[MagnitudeKind, FilterMagnitude | None] = field(default_factory=lambda: {
        "instrumental": None, "reference": None, "calibrated": None,
    })
    time_binning: TimeBinning | None = None
    # Per-filter overrides; the attribute above stays the shared default.
    filter_binnings: dict[str, TimeBinning] = field(default_factory=dict)


class Sources:
    """Collect source definitions and their optional magnitude results.

    Parameters
    ----------
    *source_infos : SourceInfo
        Definitions of the sources to collect. Each (field name, source name)
        pair must be unique. Empty collections are allowed so filtering can
        return an empty result.

    Notes
    -----
    Each source starts with three undefined results (``None``): instrumental,
    reference/catalog, and calibrated magnitudes. A FilterMagnitude may itself
    contain NaN for individual filters; this differs from an absent result.

    Integer indexing, name lookup, slicing, filtering, and iteration all return
    Sources objects, including single-source collections. These selections
    share measurement records and light-curve binning rules with their parent.
    Setting or clearing either through a view also updates the parent. Metadata and
    FilterMagnitude objects are stored by reference, without copying.

    Photometry is performed separately. Explicit zero-point, diagnostic plotting,
    and target-calibration methods operate on the stored results, without
    converting magnitude systems. Setting a result alone never calibrates it.
    """

    def __init__(self, *source_infos: SourceInfo) -> None:
        """Create a source collection with independent result records keyed by field and name."""
        self._source_infos = tuple(source_infos)
        self._zero_point_statistics: _ZeroPointStatistics | None = None
        self._records: dict[SourceKey, _SourceRecord] = {}

        for info in self._source_infos:
            if not isinstance(info, SourceInfo):
                raise TypeError(
                    "Each source must be a SourceInfo object. "
                    "For an iterable, use Sources.from_list(source_infos)."
                )
            key = self._key(info)
            if key in self._records:
                raise ValueError(
                    f"Duplicate source in observation field: {key!r}."
                )
            self._records[key] = _SourceRecord()

    @staticmethod
    def _key(info: SourceInfo) -> SourceKey:
        """Identify a source by its observation field name and source name."""
        return (info.observation_field.field_name, info.source_name)

    @classmethod
    def from_list(cls, source_infos: Iterable[SourceInfo]) -> Self:
        """Create a collection from an iterable of source definitions."""
        return cls(*source_infos)

    @classmethod
    def combine(cls, *collections: Sources) -> Self:
        """Combine collections while sharing their existing measurement records.

        Preserve input/source order, result slots and binning rules. Updating the
        combined view updates the original collections, just like a selection.
        Repeated selections of the same shared record are deduplicated. Separate
        records claiming the same (field_name, source_name) raise ValueError
        instead of arbitrarily choosing one owner's results. Source roles may
        coexist within a field; role is not part of the source identity.
        """
        infos: list[SourceInfo] = []
        records: dict[SourceKey, _SourceRecord] = {}
        for collection in collections:
            if not isinstance(collection, Sources):
                raise TypeError("Each collection must be a Sources object.")
            for info in collection.source_infos:
                key = cls._key(info)
                record = collection._records[key]
                if key in records:
                    if records[key] is not record:
                        raise ValueError(f"Conflicting independent source records: {key!r}.")
                    continue
                infos.append(info)
                records[key] = record
        combined = cls(*infos)
        combined._records = records
        return combined

    @property
    def source_infos(self) -> tuple[SourceInfo, ...]:
        """Return source metadata in collection order."""
        return self._source_infos

    @property
    def source_names(self) -> tuple[str, ...]:
        """Return names in order; names may repeat across different fields."""
        return tuple(info.source_name for info in self._source_infos)

    @property
    def nsources(self) -> int:
        """Return the number of sources (also available through len)."""
        return len(self)

    @property
    def source_info(self) -> SourceInfo:
        """Return metadata when this collection contains exactly one source."""
        return self.get_info()

    def __len__(self) -> int:
        """Return the number of sources in the collection."""
        return len(self._source_infos)

    def __repr__(self) -> str:
        """Summarize the collection or show coordinates and result status for one source."""
        if len(self) != 1:
            return (
                f"Sources(nsources={len(self)}, "
                f"source_names={self.source_names!r})"
            )

        info = self._source_infos[0]
        coordinates = info.source_coordinate.icrs.to_string(
            "hmsdms", precision=2, pad=True, sep=":"
        )
        results = self._records[self._key(info)].magnitudes
        statuses = ", ".join(
            f"{kind}={'undefined' if results[kind] is None else 'defined'}"
            for kind in MAGNITUDE_KINDS
        )
        return (
            "Sources(\n"
            f"  source_name={info.source_name!r},\n"
            f"  coordinates (ICRS): {coordinates},\n"
            f"  magnitudes: {statuses}\n"
            ")"
        )

    def __iter__(self) -> Iterator[Self]:
        """Iterate over single-source collections sharing these results."""
        for index in range(len(self)):
            yield self[index]

    def __getitem__(self, index: int | slice | str) -> Self:
        """Select by position, slice, or an unambiguous source name.

        Missing names raise KeyError. Ambiguous names raise ValueError; use
        ``for_field(field_name)[source_name]`` to disambiguate.
        """
        if isinstance(index, str):
            infos = (self.get_info(index),)
        elif isinstance(index, slice):
            infos = self._source_infos[index]
        elif isinstance(index, int):
            infos = (self._source_infos[index],)
        else:
            raise TypeError("Source index must be an integer, slice, or name.")
        return self._select(infos)

    def _select(self, infos: Iterable[SourceInfo]) -> Self:
        """Return a selection that shares the original sources' result records."""
        selected = type(self)(*infos)
        selected._records = {
            self._key(info): self._records[self._key(info)]
            for info in selected.source_infos
        }
        return selected

    def get_info(
        self,
        source_name: str | None = None,
        *,
        field_name: str | None = None,
    ) -> SourceInfo:
        """Resolve one source, optionally restricting its observation field.

        Omitting source_name is useful for a single-source collection.
        No match raises KeyError; more than one match raises ValueError.
        """
        if source_name is not None and not isinstance(source_name, str):
            raise TypeError("source_name must be a string or None.")
        if field_name is not None and not isinstance(field_name, str):
            raise TypeError("field_name must be a string or None.")
        matches = [
            info for info in self._source_infos
            if (source_name is None or info.source_name == source_name)
            and (field_name is None
                 or info.observation_field.field_name == field_name)
        ]
        if not matches:
            raise KeyError(
                f"No source matches name={source_name!r}, field={field_name!r}."
            )
        if len(matches) != 1:
            raise ValueError(
                "Selection is ambiguous; specify source_name and, "
                "if necessary, field_name to select exactly one source."
            )
        return matches[0]

    def for_field(self, field_name: str) -> Self:
        """Select sources with the given observation-field name."""
        if not isinstance(field_name, str):
            raise TypeError("field_name must be a string.")
        return self._select(
            info for info in self._source_infos
            if info.observation_field.field_name == field_name
        )

    def by_role(self, source_role: SourceRole) -> Self:
        """Select science or standard sources without changing their order."""
        if source_role not in VALID_SOURCE_ROLES:
            raise ValueError("source_role must be 'science' or 'standard'.")
        return self._select(
            info for info in self._source_infos
            if info.source_role == source_role
        )

    def get_time_binning(
        self, *, source_name: str | None = None, field_name: str | None = None,
        filter_name: str | None = None,
    ) -> TimeBinning | None:
        """Return a source's rule, or None for the planner default.

        With ``filter_name`` the filter's own override wins; otherwise the
        shared default applies, so one rule can cover every filter.
        """
        info = self.get_info(source_name, field_name=field_name)
        record = self._records[self._key(info)]
        if filter_name is None:
            return record.time_binning
        return record.filter_binnings.get(filter_name, record.time_binning)

    def set_time_binning(
        self, spec: TimeBinning | None, *,
        source_name: str | None = None, field_name: str | None = None,
        filter_name: str | None = None,
    ) -> None:
        """Set a rule before or after image selection, or clear it with None.

        Without ``filter_name`` the rule is the shared default for every filter.
        With ``filter_name`` it overrides that filter only; passing None there
        removes the override so the filter falls back to the shared default.
        """
        from ..light_curve._binning import TimeBinning

        if spec is not None and not isinstance(spec, TimeBinning):
            raise TypeError('spec must be a TimeBinning or None.')
        info = self.get_info(source_name, field_name=field_name)
        record = self._records[self._key(info)]
        if filter_name is None:
            record.time_binning = spec
        elif spec is None:
            record.filter_binnings.pop(filter_name, None)
        else:
            record.filter_binnings[filter_name] = spec

    @staticmethod
    def _check_kind(kind: MagnitudeKind) -> None:
        """Validate the identifier for a magnitude result slot."""
        if kind not in MAGNITUDE_KINDS:
            raise ValueError(
                "kind must be 'instrumental', 'reference', or 'calibrated'."
            )

    def get_magnitudes(
        self,
        *,
        kind: MagnitudeKind,
        source_name: str | None = None,
        field_name: str | None = None,
    ) -> FilterMagnitude | None:
        """Return a source's selected result, or None when not yet defined."""
        self._check_kind(kind)
        info = self.get_info(source_name, field_name=field_name)
        return self._records[self._key(info)].magnitudes[kind]

    def set_magnitudes(
        self,
        *,
        kind: MagnitudeKind,
        magnitudes: FilterMagnitude | None,
        source_name: str | None = None,
        field_name: str | None = None,
    ) -> None:
        """Attach or replace a result; pass None to clear it.

        The measurement must use the exact Telescope instance associated with
        the source's observation field. Instrumental results must be labeled
        'instrumental'; reference and calibrated results must be AB or Vega.
        These checks do not convert systems or calculate any values.
        """
        self._check_kind(kind)
        info = self.get_info(source_name, field_name=field_name)
        if magnitudes is not None:
            if not isinstance(magnitudes, FilterMagnitude):
                raise TypeError("magnitudes must be a FilterMagnitude or None.")
            if magnitudes.telescope is not info.observation_field.telescope:
                raise ValueError(
                    "Magnitudes must use the observation field's Telescope "
                    "instance."
                )
            allowed_systems = (
                ("instrumental",) if kind == "instrumental" else ("AB", "Vega")
            )
            if magnitudes.magnitude_system not in allowed_systems:
                raise ValueError(
                    f"Magnitude system {magnitudes.magnitude_system!r} "
                    f"is incompatible with kind={kind!r}."
                )
        self._records[self._key(info)].magnitudes[kind] = magnitudes

    def show_magnitudes(
        self,
        *,
        kind: MagnitudeKind = "calibrated",
        format: Literal["table", "google_sheets", "tsv"] = "table",
        filters: Sequence[str] | None = None,
        columns: Sequence[str] | None = None,
        include_header: bool = True,
    ) -> None:
        """Print one compact magnitude summary per source in collection order.

        Parameters
        ----------
        kind : {"instrumental", "reference", "calibrated"}, optional
            Result slot to display. Default is ``"calibrated"``.
        format : {"table", "google_sheets", "tsv"}, optional
            Default ``"table"`` retains the readable per-source summaries.
            ``"google_sheets"`` displays notebook copy boxes, one per source,
            matching a vertical griz spreadsheet. ``"tsv"`` prints raw TSV.
        filters : sequence of str or None, optional
            Filter names or telescope aliases in the desired row order, for
            example ("SDSS_g", "SDSS_r", "SDSS_i", "SDSS_z"). None uses all
            telescope filters, except Google Sheets defaults to griz on SDSS
            telescopes. Sources remain in collection order.
        columns : sequence of str or None, optional
            Spreadsheet columns, in order. Choices are source_name, ra, dec,
            field_name, magnitude_system, filter, magnitude, error, significance.
            None includes all for TSV. Google Sheets defaults to instrumental
            magnitude, applied correction, calibrated magnitude, error and
            significance for calibrated results. Explicit columns select the
            chosen result's fields instead. Only for spreadsheet output.
        include_header : bool, optional
            Include column names in raw TSV output. Default True. Notebook
            copy boxes always exclude headers so they paste into data cells.

        Notes
        -----
        Show the source name, ICRS RA/Dec (sexagesimal, on one space-separated
        line), and field once,
        followed by the magnitude-system
        label and FilterMagnitude.to_table's filter, magnitude, error and
        significance columns. Missing values remain ``--`` and upper-limit
        errors retain the existing ``UL (-99)`` display. An undefined result
        is reported explicitly without creating a placeholder measurement.

        Spreadsheet output uses one row per source/filter, blank cells for
        missing measurements, four decimals for magnitudes/errors, and two
        for significance. Upper-limit errors remain the numeric sentinel -99.
        Undefined results retain their filter rows with blank measurements.
        RA uses hours and Dec uses signed degrees, both in ICRS.
        Google Sheets copy boxes keep metadata separate from measurement cells.
        Their STD correction is the stored calibrated magnitude minus the stored
        instrumental magnitude (six decimals), blank when either is missing.
        Buttons and manual selection copy only the contents of the chosen box.

        This method only formats existing results. It does not calculate,
        calibrate, modify or save measurements. Use selections such as
        ``by_role("science")`` before calling to restrict the displayed sources.
        """
        self._check_kind(kind)
        if format not in ("table", "google_sheets", "tsv"):
            raise ValueError("format must be 'table', 'google_sheets', or 'tsv'.")
        available_columns = (
            "source_name", "ra", "dec", "field_name", "magnitude_system",
            "filter", "magnitude", "error", "significance",
        )
        selected_columns = available_columns if columns is None else tuple(columns)
        if not selected_columns or any(
            c not in available_columns for c in selected_columns
        ):
            raise ValueError(f"columns must select from {available_columns!r}.")
        if format == "table" and (columns is not None or not include_header):
            raise ValueError("columns and include_header=False require spreadsheet output.")
        if isinstance(filters, str):
            raise TypeError("filters must be a sequence of filter names, not a string.")
        selected_filters = None if filters is None else tuple(filters)
        if selected_filters is not None and not selected_filters:
            raise ValueError("filters must contain at least one filter.")
        if format == "google_sheets":
            from ._magnitude_display import show_google_sheets

            show_google_sheets(self, kind, selected_filters, columns)
            return
        summaries: list[str] = []
        spreadsheet = StringIO()
        writer = csv.writer(spreadsheet, delimiter="\t", lineterminator="\n")
        if include_header:
            writer.writerow(selected_columns)

        for info in self._source_infos:
            magnitudes = self._records[self._key(info)].magnitudes[kind]
            telescope = info.observation_field.telescope
            filter_names = (
                telescope.filters() if selected_filters is None else tuple(
                    telescope.resolve_filter_alias(name) for name in selected_filters
                )
            )
            if len(set(filter_names)) != len(filter_names):
                raise ValueError("filters must resolve to distinct telescope filters.")
            coordinate = info.source_coordinate.icrs
            ra = coordinate.ra.to_string(
                unit="hourangle", sep=":", precision=3, pad=True,
            )
            dec = coordinate.dec.to_string(
                unit="deg", sep=":", precision=3, pad=True, alwayssign=True,
            )
            if format != "table":
                for filter_name in filter_names:
                    values = dict.fromkeys(available_columns, "")
                    values.update(
                        source_name=info.source_name, ra=ra, dec=dec,
                        field_name=info.observation_field.field_name,
                        filter=filter_name,
                    )
                    if magnitudes is not None:
                        row = magnitudes.qtable[
                            magnitudes.filter_names.index(filter_name)
                        ]
                        values["magnitude_system"] = magnitudes.magnitude_system
                        for name, precision in (
                            ("magnitude", 4), ("error", 4), ("significance", 2),
                        ):
                            value = (
                                float(row[name].value) if name != "significance"
                                else float(row[name])
                            )
                            values[name] = (
                                "" if math.isnan(value)
                                else f"{value:.{precision}f}"
                            )
                    writer.writerow([values[name] for name in selected_columns])
                continue
            heading = (
                f"{info.source_name}\n"
                f"RA / Dec (ICRS): {ra} {dec}\n"
                f"Field: {info.observation_field.field_name}"
            )
            table = (
                magnitudes.to_table(filters=filter_names) if magnitudes is not None
                else f"No {kind} magnitudes available."
            )
            summaries.append(f"{heading}\n{table}")

        if format != "table":
            print(spreadsheet.getvalue(), end="")
        else:
            print("\n\n".join(summaries) if summaries else "No sources to display.")

    def calculate_zero_points(
        self, sigma: float = 3.0, *, min_significance: float = 3.0
    ) -> DataFrame:
        """Calculate and store per-filter standard-star zero points.

        Use standard-role sources with finite reference/instrumental magnitudes,
        no instrumental upper-limit flag, and detection significance at least
        ``min_significance``. Preserve the legacy method: reference minus
        instrumental magnitude, one pass of scipy.stats.zscore filtering at
        ``sigma``, then an unweighted arithmetic mean. A singleton or constant
        sample is retained rather than rejected by undefined z-scores.

        Return an independent pandas DataFrame with per-filter ``zero_point``
        and population ``scatter`` (both numerical magnitudes), sample counts,
        and magnitude-system labels. Scatter describes retained stars; it is
        not propagated as a zero-point uncertainty. Neither catalog errors nor
        instrumental errors weight the mean. No exposure-time correction,
        color transformation, extinction or aperture correction is applied.

        All standards must share one Telescope instance and reference magnitude
        system. Science-role sources in a mixed collection are ignored. A filter
        without eligible standards has NaN results; no eligible filter raises
        ValueError. Source magnitude slots are never changed by this method.
        """
        from ._zero_points import calculate_zero_points

        result = calculate_zero_points(self, sigma, min_significance)
        self._zero_point_statistics = result
        return result.summary.copy(deep=True)

    def _get_zero_point_statistics(self) -> _ZeroPointStatistics:
        """Require an existing result that still matches the standard inputs."""
        from ._zero_points import standard_signature

        result = self._zero_point_statistics
        if result is None:
            raise RuntimeError("Call calculate_zero_points() first.")
        if result.signature != standard_signature(self):
            raise RuntimeError(
                "Standard-star measurements changed; call calculate_zero_points() again."
            )
        return result

    @property
    def zero_points(self) -> DataFrame:
        """Return a copy of the current per-filter summary; values are in mag."""
        return self._get_zero_point_statistics().summary.copy(deep=True)

    def save_zero_point_to(
        self, images: str | Path | Iterable[str | Path] | ImageInput, *,
        overwrite: bool = False,
    ) -> tuple[Path, ...]:
        """Save calculated zero points in the primary headers of working FITS.

        Accept one path, an iterable of paths, an ImageFileCollection, or an
        ImageCollectionGroup. Match each Light or Master Light by FILTER using
        the standards' Telescope. Collections may also contain calibration
        frames, which are skipped. Explicit paths must be Light or Master Light.
        Missing zero points and conflicting cards are checked before writing.
        Use overwrite=True to replace conflicting zero-point cards. Identical
        cards are reused. Return the matched files, including unchanged files.

        The caller selects compatible observations. This records a zero point
        without changing pixels or applying calibration to measured magnitudes.
        """
        from ._zero_points import save_zero_point_to

        return save_zero_point_to(
            self._get_zero_point_statistics(), images, overwrite=overwrite,
        )

    @property
    def zero_point_details(self) -> DataFrame:
        """Return per-star/filter magnitudes, zero points and selection reasons.

        Numeric magnitude columns are in mag. The returned DataFrame is a
        defensive copy and includes excluded measurements for inspection.
        """
        return self._get_zero_point_statistics().details.copy(deep=True)

    def plot_zero_point_statistics(
        self,
        *,
        reference_offset: float = 0.1,
        save_path: str | Path | None = None,
    ) -> Figure:
        """Show one panel per measured filter using the stored zero points.

        Plot all finite individual zero points, with retained points in blue,
        sigma-clipped points as gray crosses, other excluded finite points as
        orange crosses, and the retained average in green. Purple dashed lines
        show actual single-pass limits from the initial eligible mean/std.
        Each panel reports retained/rejected counts and, when present, the
        number of unavailable offsets that have no finite value to plot.
        Red lines at average +/- ``reference_offset`` mag are visual guides,
        not clipping thresholds or uncertainty bounds. Return the Figure for
        further inspection. Save only when ``save_path`` is explicitly supplied.
        Call calculate_zero_points first; modified standard inputs require a
        fresh calculation. Plotting never recalculates or changes the result.
        """
        from ._zero_points import plot_zero_point_statistics

        return plot_zero_point_statistics(
            self._get_zero_point_statistics(), reference_offset, save_path
        )

    def calibrate_targets(self, *, standard_sources: Sources) -> DataFrame:
        """Apply standard-star zero points to all science sources in this view.

        Reuse the supplied collection's inspected zero points. If none have
        been calculated, calculate them with the default thresholds first.
        Changed standard inputs require an explicit recalculation. Standards
        may share the science observation field or occupy a separate field.

        Add each filter's zero point to the original instrumental magnitude
        and write a new FilterMagnitude to the calibrated slot. Preserve the
        instrumental errors and significance exactly, including the -99 mag
        upper-limit error flag. Catalog errors and zero-point uncertainty are
        deliberately not propagated. The output system follows the reference
        magnitudes; there is no AB/Vega conversion.

        Return a pandas DataFrame of all science source/filter results, with
        magnitude/error values in mag. Missing instrumental values remain NaN;
        a source without instrumental results has no calibrated result. A
        finite instrumental value without a usable zero point, or a Telescope
        mismatch, raises before any calibrated slot is updated. Repeated calls
        always use instrumental magnitudes, never already calibrated values.
        """
        from ._zero_points import calibrate_targets

        if not isinstance(standard_sources, Sources):
            raise TypeError("standard_sources must be a Sources object.")
        if standard_sources._zero_point_statistics is None:
            standard_sources.calculate_zero_points()
        result = standard_sources._get_zero_point_statistics()
        return calibrate_targets(self, result)
