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

The OSU Tidal Inversion Software (`OTIS <https://www.tpxo.net/otis>`_) was developed by Lana Erofeeva and Gary Egbert (`copyright OSU <https://www.tpxo.net/tpxo-products-and-registration>`_).
The Goddard Ocean Tide models (GOT) are developed by Richard Ray at NASA Goddard Space Flight Center (GSFC).
The Finite-Element Solution (FES) model is distributed by `AVISO <https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/global-tide-fes.html>`_ with funding and support coming from CNES.

Acknowledgements
================

This software stems from the works of Laurie Padman and Fran\ |ccedil|\ ois Primeau, both of whom we lost in 2026.
Laurie made immeasurable contributions towards our understanding of Antarctic tides and ice-ocean interactions.
He was a generous mentor, collaborator and friend.
Fran\ |ccedil|\ ois developed the sparse shallow-water modeling approach at the heart of this package.
I have spent *years* learning from Fran\ |ccedil|\ ois, from my time as a grad student at UC Irvine to today.
They were both *absolutely* brilliant, and I am grateful to have known them and learned from them.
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
