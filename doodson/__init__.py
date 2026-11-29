"""
A tide simulation toolkit for Python
====================================

doodson is a Python-based tidal simulation software for estimating ocean tides.

The package is a companion to the pyTMD tidal prediction software.
"""

import doodson.utilities
import doodson.version
import doodson.writer
from doodson.forward import ForwardModel
from doodson.model import BaseModel, CGrid

# get version information
__version__ = doodson.version.version
