"""Source-specific time binning and exposure previews for light curves."""

from ._binning import TimeBinning
from ._planning import LightCurvePlan

__all__ = [
    'LightCurvePlan',
    'TimeBinning',
]
