# doodson

Python-based tidal simulation software

`doodson` (a Differential Operator Ocean Dynamics SimulatiON software) is named in honor of British oceanographer Arthur Thomas Doodson, who advanced the use of harmonic analysis for tidal prediction

## About

<table>
  <tr>
    <td><b>License:</b></td>
    <td>
        <a href="https://github.com/pyTMD/doodson/blob/main/LICENSE" alt="License"><img src="https://img.shields.io/github/license/pyTMD/doodson"></a>
    </td>
  </tr>
</table>

For more information on our companion software: see the documentation at [pytmd.readthedocs.io](https://pytmd.readthedocs.io/)

## Installation

Development version from GitHub:

```bash
python3 -m pip install git+https://github.com/pyTMD/doodson.git
```

### Running with Pixi

Alternatively, you can use [Pixi](https://pixi.sh/) for a streamlined workspace environment:

1. Install Pixi following the [installation instructions](https://pixi.sh/latest/#installation)
2. Clone the project repository:

```bash
git clone https://github.com/pyTMD/doodson.git
```

3. Move into the `doodson` directory

```bash
cd doodson
```

4. Install dependencies and start a shell:

```bash
pixi run shell
```

This will automatically create the environment and install all dependencies.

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

## Credits

The Tidal Model Driver ([TMD](https://github.com/EarthAndSpaceResearch/TMD_Matlab_Toolbox_v2.5)) Matlab Toolbox was developed by Laurie Padman, Lana Erofeeva and Susan Howard.
An updated version of the TMD Matlab Toolbox ([TMD3](https://github.com/chadagreene/Tide-Model-Driver)) was developed by Chad Greene.
The OSU Tidal Inversion Software (OTIS) and OSU Tidal Prediction Software ([OTPS](https://www.tpxo.net/otps)) were developed by Lana Erofeeva and Gary Egbert ([copyright OSU](https://www.tpxo.net/tpxo-products-and-registration), licensed for non-commercial use).
The NASA Goddard Space Flight Center (GSFC) PREdict Tidal Heights (PERTH3) software was developed by Richard Ray and Remko Scharroo.
An updated and more versatile version of the NASA GSFC tidal prediction software ([PERTH5](https://codeberg.org/rray/perth5)) was developed by Richard Ray.
The [pyFES](https://github.com/CNES/aviso-fes) prediction software was funded and supported by CNES and the FES model is distributed by [AVISO](https://www.aviso.altimetry.fr/en/data/products/auxiliary-products/global-tide-fes.html).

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
