#!/usr/bin/env python
"""
utilities.py
Written by Tyler Sutterley (11/2026)
Management utilities for auxiliary files

UPDATE HISTORY:
    Written 11/2026
"""

from __future__ import annotations

import inspect
import pathlib

__all__ = ["get_data_path"]


# PURPOSE: get absolute path within a package from a relative path
def get_data_path(relpath: list | str | pathlib.Path):
    """
    Get the absolute path within a package from a relative path

    Parameters
    ----------
    relpath: list, str or pathlib.Path
        Relative path
    """
    # current file path
    filename = inspect.getframeinfo(inspect.currentframe()).filename
    filepath = pathlib.Path(filename).absolute().parent
    if isinstance(relpath, list):
        # use *splat operator to extract from list
        return filepath.joinpath(*relpath)
    elif isinstance(relpath, (str, pathlib.Path)):
        return filepath.joinpath(relpath)
