#%% Version, read from the metadata of the installed package (written in pyproject.toml only)
from importlib.metadata import PackageNotFoundError, version

try:
    __version__ = version("oscilate")
except PackageNotFoundError:   # source tree used without being installed
    __version__ = "unknown"

#%% Public API
from . import MMS
from . import sympy_functions
