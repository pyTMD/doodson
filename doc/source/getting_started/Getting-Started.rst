.. _getting-started:

===============
Getting Started
===============

.. tip::

    See the :ref:`example notebooks <examples>` for complete simulations using ``doodson``.

``doodson`` estimates ocean tides by solving the :ref:`shallow water equations <shallow-water-equations>` on a finite difference grid.
The general workflow for running a simulation is:

1) Build a :ref:`grid <setup-grid>` with bathymetry
2) Choose the :ref:`constituents and model parameters <model-parameters>`
3) Set the :ref:`open boundary conditions <setup-boundaries>` (for regional models)
4) :ref:`Solve <solve>` in the frequency domain or step forward in the time domain
5) Use the output :ref:`elevations and transports <model-outputs>`

.. _setup-grid:

Grids
=====

:py:class:`doodson.CGrid` creates an :ref:`arakawa-c-grid` from a spatial extent (``xmin``, ``xmax``, ``ymin``, and ``ymax``) and grid spacing (``dx`` and ``dy``).
The bathymetry is the water column thickness in meters (*positive*), and is zero over land.
Grids can also be created from an ``xarray.DataArray`` of bathymetry with ``x`` and ``y`` dimensions:

.. code-block:: python

    grid = doodson.CGrid.initialize(bathymetry, crs=3031)

By default, any cell with a positive thickness is valid (wet).
An additional mask can be provided during the grid setup in order to exclude other cells.

.. _model-parameters:

Constituents and Parameters
===========================

Constituents are set as a list of names in the same convention as ``pyTMD``.
``pyTMD`` is used for looking up or calculating the constituent frequencies, equilibrium amplitudes, and nodal corrections.

Some of the adjustable model parameters are:

.. list-table:: Model Parameters
    :header-rows: 1
    :widths: 20 80

    * - Parameter
      - Description
    * - ``beta``
      - scaling factor for load tides and self-attraction
    * - ``sal``
      - self-attraction and loading elevations for each constituent
    * - ``c_drag``
      - quadratic bottom drag coefficient (constant or spatially variable)
    * - ``kappa``
      - linear bottom drag coefficient (1/s)
    * - ``nu``
      - horizontal eddy viscosity (m\ :sup:`2`/s)
    * - ``min_depth``
      - minimum water column thickness (m)
    * - ``coriolis``
      - treatment of Coriolis effects
    * - ``astronomical``
      - include the astronomical tide generating force

See :py:class:`doodson.BaseModel` for the full list of parameters.

.. _setup-sal:

Self-Attraction and Loading
===========================

By default, the effects of self-attraction and loading (SAL) are approximated by scaling the pressure gradient by :math:`1 - \beta`.
Alternatively, the SAL effects can be prescribed as gridded complex elevations for each constituent.

.. _setup-boundaries:

Open Boundaries
===============

Regional models need to be forced with elevations along their :ref:`open boundaries <open-boundaries>`.
The open boundary is set with a mask on the elevation nodes.
The boundary conditions are a dictionary of complex elevations on the full grid for each constituent.
Elevations with an amplitude :math:`A` and phase lag :math:`G` are :math:`A e^{-iG}` [see :ref:`harmonic-convention`].

.. note::

    Constituents that are not in the forcing data default to zero elevation at the boundary nodes

.. _solve:

Solvers
=======

:py:class:`doodson.BaseModel` solves the linear equations for each constituent [see :ref:`frequency-domain`]
:py:class:`doodson.ForwardModel` steps the model forward in time [see :ref:`time-stepping`] and can use non-linear parameters such as :ref:`quadratic bottom drag <bottom-drag>`.
Harmonic constants can be calculated by recording the model states during a run [see :ref:`forward-harmonic-analysis`]

All models use the sparse direct solvers in ``scipy``, which use `SuperLU <https://portal.nersc.gov/project/sparse/superlu/>`_ or `UMFPACK <https://github.com/scikit-umfpack/scikit-umfpack>`_ backends.
UMFPACK (a component of `SuiteSparse <https://people.engr.tamu.edu/davis/suitesparse.html>`_) can factorize the systems much faster than SuperLU for larger grids, but may also have slower individual solve times.

.. _model-outputs:

Outputs
=======

Harmonic solutions are returned as an ``xarray.DataTree`` with separate groups for the elevations (``z``) and the transports (``U`` and ``V``).
Each group has coordinates for its own :ref:`C-grid nodes <arakawa-c-grid>`, and has:

- a complex variable for each constituent, which is ``NaN`` at invalid (dry) nodes
- ``bathymetry``: water column thickness (m)
- ``mask``: valid (wet) nodes

Units
-----

- ``z``: elevations in meters (:math:`m`)
- ``U``: transports in the x-direction in square meters per second (:math:`m^2/s`)
- ``V``: transports in the y-direction in square meters per second (:math:`m^2/s`)

Transports can be converted to depth-averaged currents by dividing by the group's ``bathymetry`` field.
Within ``doodson``, uppercase denotes transports (``U`` and ``V``) and lowercase denotes currents (``u`` and ``v``).
The nodes for *both* transports and currents are denoted as ``u`` and ``v`` nodes.

.. important::

    The transports are in the *grid* x and y directions.
    For projected grids (such as polar stereographic), they are **not** rotated to be zonal and meridional.
    Functions to perform these rotations are available in the model class.

Spatial Coordinates
===================

The default coordinate system in ``doodson`` is WGS84 geodetic coordinates in latitude and longitude.
Other coordinate reference systems can be set with the ``crs`` keyword argument using any definition supported by ``pyproj`` (such as an ``EPSG`` code).
Geographic grids that span 360 degrees of longitude are automatically periodic, and grids in stereographic projections account for the map distortion.

Time
====

Model time is counted in seconds, and by default starts at time zero.
The date and time (UTC) for model time zero can be set with an epoch when initializing the model.
When using an epoch, the astronomical arguments and nodal corrections are calculated for each time step of the simulation.
Otherwise, the astronomical arguments are initialized to be zero at model time zero, and nodal corrections are neglected all together.

.. tip::

    See the :ref:`background material <background>` and :ref:`glossary <tide-glossary>` for more information on the theory and methods.
