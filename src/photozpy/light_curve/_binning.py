"""Source-level definitions of time windows for light curves."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import astropy.units as u
from astropy.time import Time, TimeDelta
import numpy as np


def _time(value: Time | None, name: str, *, ndim: int) -> Time:
    """Validate an Astropy time and return an immutable TAI copy."""
    if not isinstance(value, Time):
        raise TypeError(f'{name} must be an astropy.time.Time.')
    if value.ndim != ndim or np.any(value.mask) or not np.all(np.isfinite(value.jd1)):
        shape = 'a scalar' if ndim == 0 else 'a one-dimensional array'
        raise ValueError(f'{name} must be {shape} of finite, unmasked times.')
    result = value.tai.copy()
    result.writeable = False
    return result


@dataclass(frozen=True, slots=True, eq=False)
class TimeBinning:
    """A source's binning rule, independent of any image collection.

    Use :meth:`per_exposure`, :meth:`fixed` or :meth:`intervals` to create a
    rule. Fixed widths are elapsed time. Explicit windows use [start, end).
    Times are copied on construction and stored in TAI for comparisons.
    """

    mode: Literal['per_exposure', 'fixed', 'intervals']
    width: u.Quantity | TimeDelta | None = None
    origin: Time | None = None
    starts: Time | None = None
    ends: Time | None = None

    def __post_init__(self) -> None:
        """Validate and normalize parameters for the selected binning mode."""
        if self.mode == 'per_exposure':
            if any(value is not None for value in (self.width, self.origin, self.starts, self.ends)):
                raise ValueError('Per-exposure binning does not take window parameters.')
            return

        if self.mode == 'fixed':
            if self.starts is not None or self.ends is not None:
                raise ValueError('Fixed binning takes a width and origin.')
            if not isinstance(self.width, (u.Quantity, TimeDelta)):
                raise TypeError('width must be a time quantity or TimeDelta.')
            seconds = self.width.to_value(u.s)
            if np.ndim(seconds) or not np.isfinite(seconds) or seconds <= 0:
                raise ValueError('width must be a finite, positive scalar duration.')
            duration = TimeDelta(seconds, format='sec')
            duration.writeable = False
            object.__setattr__(self, 'width', duration)
            object.__setattr__(self, 'origin', _time(self.origin, 'origin', ndim=0))
            return

        if self.mode != 'intervals':
            raise ValueError(f'Unknown time binning mode: {self.mode!r}.')
        if self.width is not None or self.origin is not None:
            raise ValueError('Manual intervals take starts and ends.')
        starts = _time(self.starts, 'starts', ndim=1)
        ends = _time(self.ends, 'ends', ndim=1)
        if not len(starts) or starts.shape != ends.shape or np.any(ends <= starts):
            raise ValueError('Supply equally many starts and ends, with start < end in each interval.')
        order = starts.argsort()
        starts, ends = starts[order], ends[order]
        if np.any(starts[1:] < ends[:-1]):
            raise ValueError('Manual intervals must not overlap.')
        starts.writeable = ends.writeable = False
        object.__setattr__(self, 'starts', starts)
        object.__setattr__(self, 'ends', ends)

    @classmethod
    def per_exposure(cls) -> TimeBinning:
        """Assign each file to its own bin, including simultaneous exposures."""
        return cls('per_exposure')

    @classmethod
    def fixed(cls, width: u.Quantity | TimeDelta, *, origin: Time) -> TimeBinning:
        """Use the elapsed-time grid anchored at an explicit instant."""
        return cls('fixed', width=width, origin=origin)

    @classmethod
    def intervals(cls, *, starts: Time, ends: Time) -> TimeBinning:
        """Use a list of nonoverlapping time intervals of any width or spacing."""
        return cls('intervals', starts=starts, ends=ends)
