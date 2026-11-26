"""ColorLab: colour trajectories from potential- or time-resolved transmission spectra."""

__version__ = "0.1.0.dev0"

from .analysis import compare, compute  # noqa: E402
from .core import VISIBLE, Settings  # noqa: E402
from .importer import read_series  # noqa: E402

__all__ = ["Settings", "VISIBLE", "compare", "compute", "read_series", "__version__"]
