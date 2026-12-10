# doodson

Python-based tidal simulation software

`doodson` (a Differential Operator Ocean Dynamics SimulatiON software) is named in honor of British oceanographer Arthur Thomas Doodson, who advanced the use of harmonic analysis for tidal prediction

This software is *experimental* and in development.
It is created with the intent to estimate ocean tide constituents via hydrodynamic simulation.

## About

<table>
  <tr>
    <td><b>Tests:</b></td>
    <td>
        <a href="https://doodson.readthedocs.io/en/latest/?badge=latest" alt="Documentation Status"><img src="https://readthedocs.org/projects/doodson/badge/?version=latest"></a>
        <a href="https://github.com/pyTMD/doodson/actions/workflows/python-request.yml" alt="Build"><img src="https://github.com/pyTMD/doodson/actions/workflows/python-request.yml/badge.svg"></a>
        <a href="https://github.com/pyTMD/doodson/actions/workflows/ruff-format.yml" alt="Ruff"><img src="https://github.com/pyTMD/doodson/actions/workflows/ruff-format.yml/badge.svg"></a>
    </td>
  </tr>
  <tr>
    <td><b>License:</b></td>
    <td>
        <a href="https://github.com/pyTMD/doodson/blob/main/LICENSE" alt="License"><img src="https://img.shields.io/github/license/pyTMD/doodson"></a>
    </td>
  </tr>
</table>

For more information: see the documentation at [doodson.readthedocs.io](https://doodson.readthedocs.io/) or our companion software documentation at [pytmd.readthedocs.io](https://pytmd.readthedocs.io/)

## Installation

Development version from GitHub:

```bash
python3 -m pip install git+https://github.com/pyTMD/doodson.git
```

### Running with Pixi

Alternatively, you can use [Pixi](https://pixi.prefix.dev/) for a streamlined workspace environment:

1. Install Pixi following the [installation instructions](https://pixi.prefix.dev/latest/#installation)
2. Clone the project repository:

```bash
git clone https://github.com/pyTMD/doodson.git
```

3. Move into the `doodson` directory

```bash
cd doodson
```

4. Install dependencies and start JupyterLab:

```bash
pixi run start
```

This will automatically create the environment, install all dependencies, and launch JupyterLab in the [notebooks](https://github.com/pyTMD/doodson/tree/main/doc/source/notebooks) directory.

## Dependencies

- [numpy: Scientific Computing Tools For Python](https://numpy.org)
- [pyproj: Python interface to PROJ library](https://pypi.org/project/pyproj/)
- [pyTMD: Python-based tidal prediction software](https://pypi.org/project/pytmd)
- [scipy: Scientific Tools for Python](https://scipy.org/)
- [timescale: Python tools for time and astronomical calculations](https://pypi.org/project/timescale/)
- [xarray: N-D labeled arrays and datasets in Python](https://docs.xarray.dev/en/stable/)

## Download

The program homepage is:  
<https://github.com/pyTMD/doodson>

A zip archive of the latest version is available directly at:  
<https://github.com/pyTMD/doodson/archive/main.zip>

## Disclaimer

This package includes software developed at NASA Goddard Space Flight Center (GSFC) and the University of Washington Applied Physics Laboratory (UW-APL).
It is not sponsored or maintained by the Universities Space Research Association (USRA), AVISO, CNES or NASA.
The software is provided here for your convenience but *with no guarantees whatsoever*.
It should not be used for coastal navigation or any application that may risk life or property.

## Contributing

This project contains work and contributions from the [scientific community](./CONTRIBUTORS.md).
If you would like to contribute to the project, please have a look at the [contribution guidelines](./CONTRIBUTING.md), [open issues](https://github.com/pyTMD/doodson/issues) and [discussions board](https://github.com/pyTMD/doodson/discussions).

## Credits

The OSU Tidal Inversion Software ([OTIS](https://www.tpxo.net/otis)) was developed by Lana Erofeeva and Gary Egbert ([copyright OSU](https://www.tpxo.net/tpxo-products-and-registration)).
The Goddard Ocean Tide models (GOT) are developed by Richard Ray at NASA Goddard Space Flight Center (GSFC).
The Finite-Element Solution (FES) model is distributed by [AVISO](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/global-tide-fes.html) with funding and support coming from CNES.

## References

>  T. C. Sutterley, S. L. Howard, L. Padman, and M. R. Siegfried,
> "pyTMD: Python-based tidal prediction software". *Journal of Open Source Software*,
> 10(116), 8566, (2025). [doi: 10.21105/joss.08566](https://doi.org/10.21105/joss.08566)
> 
> T. C. Sutterley, T. Markus, T. A. Neumann, M. R. van den Broeke, J. M. van Wessem, and S. R. M. Ligtenberg,
> "Antarctic ice shelf thickness change from multimission lidar mapping", *The Cryosphere*,
> 13, 1801-1817, (2019). [doi: 10.5194/tc-13-1801-2019](https://doi.org/10.5194/tc-13-1801-2019)
>
> L. Padman, M. R. Siegfried, and H. A. Fricker,
> "Ocean Tide Influences on the Antarctic and Greenland Ice Sheets", *Reviews of Geophysics*,
> 56, 142-184, (2018). [doi: 10.1002/2016RG000546](https://doi.org/10.1002/2016RG000546)

## License

The content of this project is licensed under the [Creative Commons Attribution 4.0 Attribution license](https://creativecommons.org/licenses/by/4.0/) and the source code is licensed under the [MIT license](LICENSE).
