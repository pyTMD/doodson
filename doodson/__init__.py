"""
A tide simulation toolkit for Python
====================================

doodson is a Python-based tidal simulation software for estimating ocean tides.

The package is a companion to the pyTMD tidal prediction software.
"""

from doodson.model import CGrid, BaseModel
from doodson.forward import ForwardModel
import doodson.utilities
import doodson.version

# get version information
__version__ = doodson.version.version
