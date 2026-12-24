"""
Pre- and postprocessing D-FlowFM model input and output files
"""

from dfm_tools.deprecated_functions import *
from dfm_tools.download import *
from dfm_tools.get_nc import *
from dfm_tools.get_nc_helpers import *
from dfm_tools.hydrolib_helpers import *
from dfm_tools.meshkernel_helpers import *
from dfm_tools.interpolate_grid2bnd import *
from dfm_tools.linebuilder import *
from dfm_tools.xarray_helpers import *
from dfm_tools.xugrid_helpers import *
from dfm_tools.bathymetry import *
from dfm_tools.coastlines import *
from dfm_tools import data
from dfm_tools.modelbuilder import *
from dfm_tools.observations import *
from importlib.metadata import PackageNotFoundError, version


try:
    __version__ = version("dfm_tools")
except PackageNotFoundError:  # pragma: no cover
    # Only when importing directly from source without installation
    __version__ = "unknown"
