====================
Citation Information
====================

References
==========

This work is currently supported under the NASA Cryospheric Sciences Program
(Grant Numbers `80NSSC22K0379`_ and `80NSSC21K0911`_).

.. _80NSSC22K0379: https://app.dimensions.ai/details/grant/grant.13212262
.. _80NSSC21K0911: https://app.dimensions.ai/details/grant/grant.13210572

Dependencies
============

This software is also dependent on other commonly used Python packages:

- `numpy: Scientific Computing Tools For Python <https://numpy.org>`_
- `pyproj: Python interface to PROJ library <https://pypi.org/project/pyproj/>`_
- `pyTMD: Python-based tidal prediction software <https://pypi.org/project/pyTMD/>`_
- `scipy: Scientific Tools for Python <https://scipy.org/>`_
- `timescale: Python tools for time and astronomical calculations <https://pypi.org/project/timescale/>`_
- `xarray: N-D labeled arrays and datasets in Python <https://docs.xarray.dev/en/stable/>`_

Credits
=======

The Tidal Model Driver (TMD) Matlab Toolbox was developed by Laurie Padman, Lana Erofeeva and Susan Howard.
An updated version of the TMD Matlab Toolbox (TMD3) was developed by Chad Greene.
The OSU Tidal Inversion Software (OTIS) and OSU Tidal Prediction Software (OTPS) were developed by
Lana Erofeeva and Gary Egbert (`copyright OSU <http://volkov.oce.orst.edu/tides/COPYRIGHT.pdf>`_,
licensed for non-commercial use).
The NASA Goddard Space Flight Center (GSFC) PREdict Tidal Heights (PERTH3) software was developed by
Richard Ray and Remko Scharroo.
An updated and more versatile version of the NASA GSFC tidal prediction software (PERTH5) was developed by Richard Ray.
The pyFES prediction software was funded and supported by CNES and the FES model is distributed by AVISO.

Acknowledgements
================

Much of this software stems from the works of Laurie Padman and Fran\ |ccedil|\ ois Primeau, both of whom we lost in 2026.
Laurie made immeasurable contributions towards our understanding of Antarctic tides and ice-ocean interactions.
He was a generous mentor, collaborator and friend.
Fran\ |ccedil|\ ois developed the implicit shallow-water modeling approach at the heart of this package.
I have spent years learning from Fran\ |ccedil|\ ois, from my time as a grad student at UC Irvine to today.
They were both brilliant, and I am grateful to have known them and learned from them.
Both are deeply missed.

Disclaimer
==========

This package includes software developed at NASA Goddard Space Flight Center (GSFC) and the University
of Washington Applied Physics Laboratory (UW-APL).
It is not sponsored or maintained by the Universities Space Research Association (USRA), AVISO, CNES or NASA.

.. warning::
    Outputs from this software should be used for scientific or technical purposes only.
    This software should not be used for coastal navigation or *any application that may risk life or property*.

.. |ccedil|    unicode:: U+00E7 .. LATIN SMALL LETTER C WITH CEDILLA
