
==========================
Finite-Difference Modeling
==========================

Hydrodynamic modeling constructs tidal fields by solving the equations of motion for a fluid layer forced by the tide-generating potential.

.. _arakawa-c-grid:

Arakawa C-Grid
==============

For finite-difference models, the equations are discretized on a grid :cite:p:`Egbert:2002ge,Primeau:2007ie`.
Arakawa C-grids stagger the elevation and transport nodes, with elevations :math:`\zeta` located at the cell centers, :math:`U` transports are located on the western faces, and :math:`V` transports are located on the southern faces :cite:p:`Kantha:2000hh`.
Grids that span 360 degrees of longitude are made to be periodic in the :math:`x`-direction.

.. plot:: ./background/c-grid.py
    :caption: Staggered elevation and transport nodes on an Arakawa C-grid
    :align: center

.. _linear-operators:

Discrete Operators
==================

The :ref:`arakawa-c-grid` is ordered as a flattened vector of :math:`n = n_x n_y` nodes.
Finite difference operators can be built from four sparse *shift* operators that select the neighboring cell in each direction:

.. math::
    :label: 1.1
    :name: eq:1.1

    (\mathbf{S}_E\, \mathbf{a})_{i,j} = a_{i+1,j}, \quad
    (\mathbf{S}_W\, \mathbf{a})_{i,j} = a_{i-1,j}, \quad
    (\mathbf{S}_N\, \mathbf{a})_{i,j} = a_{i,j+1}, \quad
    (\mathbf{S}_S\, \mathbf{a})_{i,j} = a_{i,j-1}

On closed boundaries the shift past the edge of the grid is zero, and on periodic boundaries it wraps around.
Opposing shifts are transposes of each other (:math:`\mathbf{S}_E^\mathsf{T} = \mathbf{S}_W` and :math:`\mathbf{S}_N^\mathsf{T} = \mathbf{S}_S`).

Gradient
--------

The gradients of the elevation at the :math:`U` and :math:`V` nodes are the differences between neighboring cell centers:

.. math::
    :label: 1.2
    :name: eq:1.2

    \mathbf{G}_x &= \mathcal{D}\left(\Delta x_u\right)^{-1}\left(\mathbf{I} - \mathbf{S}_W\right)\\
    \mathbf{G}_y &= \mathcal{D}\left(\Delta y_v\right)^{-1}\left(\mathbf{I} - \mathbf{S}_S\right)

Divergence
----------

The divergence of the transports at the :math:`\zeta` nodes uses a finite volume form, where the net flux through the faces of each cell is divided by the area of the cell, :math:`A_z = \Delta x_z \Delta y_z`:

.. math::
    :label: 1.3
    :name: eq:1.3

    \mathbf{D}_x &= \mathcal{D}\left(A_z\right)^{-1}\left(\mathbf{S}_E - \mathbf{I}\right)\mathcal{D}\left(\Delta y_u\right)\\
    \mathbf{D}_y &= \mathcal{D}\left(A_z\right)^{-1}\left(\mathbf{S}_N - \mathbf{I}\right)\mathcal{D}\left(\Delta x_v\right)

Averaging
---------

The Coriolis terms couple each transport component to the *other* component, which is not located at the same node on a C-grid.
:math:`V` is interpolated to the :math:`U` nodes (and vice versa) by averaging the four surrounding nodes:

.. math::
    :label: 1.4
    :name: eq:1.4

    \mathbf{A}_{vu} &= \frac{1}{4}\left(\mathbf{I} + \mathbf{S}_W + \mathbf{S}_N + \mathbf{S}_N\mathbf{S}_W\right)\\
    \mathbf{A}_{uv} &= \frac{1}{4}\left(\mathbf{I} + \mathbf{S}_E + \mathbf{S}_S + \mathbf{S}_S\mathbf{S}_E\right)

Laplacian
---------

The viscous terms use the five-point Laplacian with the local step sizes at each transport node:

.. math::
    :label: 1.5
    :name: eq:1.5

    \boldsymbol{\nabla}^2_u &= \mathcal{D}\left(\Delta x_u\right)^{-2}\left(\mathbf{S}_E + \mathbf{S}_W - 2\mathbf{I}\right) + \mathcal{D}\left(\Delta y_u\right)^{-2}\left(\mathbf{S}_N + \mathbf{S}_S - 2\mathbf{I}\right)\\
    \boldsymbol{\nabla}^2_v &= \mathcal{D}\left(\Delta x_v\right)^{-2}\left(\mathbf{S}_E + \mathbf{S}_W - 2\mathbf{I}\right) + \mathcal{D}\left(\Delta y_v\right)^{-2}\left(\mathbf{S}_N + \mathbf{S}_S - 2\mathbf{I}\right)

.. _shallow-water-equations:

Shallow Water Equations
=======================

Ocean tides have horizontal scales that are much larger than the depth of the ocean.
Under this approximation, the barotropic tide can be described by the linearized shallow water equations for the volume transports :math:`U` and :math:`V` (m\ :sup:`2`/s) and the elevation :math:`\zeta` (m) :cite:p:`Egbert:2002ge,Robertson:1998kf`:

.. math::
    :label: 1.6
    :name: eq:1.6

    \frac{\partial U}{\partial t} - fV + H\frac{\partial}{\partial x}\left[g(1 - \beta)\zeta\right] + \kappa U - \nu\nabla^2 U &= H\frac{\partial}{\partial x}\left(g\zeta_{eq}\right) \\
    \frac{\partial V}{\partial t} + fU + H\frac{\partial}{\partial y}\left[g(1 - \beta)\zeta\right] + \kappa V - \nu\nabla^2 V &= H\frac{\partial}{\partial y}\left(g\zeta_{eq}\right)

.. math::
    :label: 1.7
    :name: eq:1.7

    \frac{\partial\zeta}{\partial t} + \frac{\partial U}{\partial x} + \frac{\partial V}{\partial y} = 0

where:

- :math:`f = 2\Omega\cos\theta` is the Coriolis parameter at colatitude :math:`\theta`
- :math:`g` is the normal gravity at the colatitude of each node, which is kept within the gradients so that the work done by the pressure gradients is balanced by the change in potential energy where gravity varies spatially
- :math:`H` is the water column thickness
- :math:`\beta` is a scalar approximation of the effects of :term:`load tides <Load Tide>` and ocean self-attraction
- :math:`\kappa` is a linear bottom drag coefficient (1/s)
- :math:`\nu` is the horizontal eddy viscosity (m\ :sup:`2`/s)
- :math:`\zeta_{eq}` is the :term:`equilibrium tide <Equilibrium Theory>` elevation

The scalar approximation assumes that the self-attraction and loading (SAL) elevations are proportional to the local tidal elevations, :math:`\zeta_{SAL} \approx \beta\zeta`.
These elevations can be prescribed, and the SAL elevations are included with the equilibrium tide in the forcing.
When the SAL elevations are prescribed, :math:`\beta` defaults to zero:

.. math::
    :label: 1.8
    :name: eq:1.8

    \frac{\partial U}{\partial t} - fV + H\frac{\partial}{\partial x}\left[g(1 - \beta)\zeta\right] + \kappa U - \nu\nabla^2 U &= H\frac{\partial}{\partial x}\left(g\zeta_{p}\right) \\
    \frac{\partial V}{\partial t} + fU + H\frac{\partial}{\partial y}\left[g(1 - \beta)\zeta\right] + \kappa V - \nu\nabla^2 V &= H\frac{\partial}{\partial y}\left(g\zeta_{p}\right)

where :math:`\zeta_{p} = \zeta_{eq} + \zeta_{SAL}` is the forcing potential expressed as an elevation.

The :ref:`first two equations <eq:1.6>` are the momentum equations, which balance the acceleration of the fluid with the Coriolis force, the pressure gradient, friction and the astronomical forcing.
The :ref:`third equation <eq:1.7>` is the continuity equation, which conserves the volume of the fluid.

.. _shallow-water-operator:

Shallow Water Operator
----------------------

The complete model state is a single vector :math:`\mathbf{s} = [\mathbf{U}, \mathbf{V}, \boldsymbol{\zeta}]^\mathsf{T}`.
The discrete form of :ref:`Equations 1.6 <eq:1.6>` and :ref:`1.7 <eq:1.7>` can then be written as

.. math::
    :label: 1.9
    :name: eq:1.9

    \frac{d\mathbf{s}}{dt} + \mathbf{L}\mathbf{s} = \mathbf{F}

where :math:`\mathbf{L}` is a :math:`3\times 3` block operator:

.. math::
    :label: 1.10
    :name: eq:1.10

    \mathbf{L} =
    \begin{bmatrix}
        \mathbf{M}_u\mathbf{K}_u\mathbf{M}_u & \mathbf{M}_u\mathbf{C}_{uv}\mathbf{M}_v & \mathbf{M}_u\mathbf{P}_{u} \\
        \mathbf{M}_v\mathbf{C}_{vu}\mathbf{M}_u & \mathbf{M}_v\mathbf{K}_v\mathbf{M}_v & \mathbf{M}_v\mathbf{P}_{v} \\
        \mathbf{D}_x\mathbf{M}_u & \mathbf{D}_y\mathbf{M}_v & \mathbf{0}
    \end{bmatrix}

and :math:`\mathbf{F}` is a vector of the right-hand-side terms:

.. math::
    :label: 1.11
    :name: eq:1.11

    \mathbf{F} =
    \begin{bmatrix}
        \mathcal{D}(H_u)\,\mathbf{G}_x\,\mathcal{D}(g_z)\,\boldsymbol{\zeta}_{p} \\
        \mathcal{D}(H_v)\,\mathbf{G}_y\,\mathcal{D}(g_z)\,\boldsymbol{\zeta}_{p} \\
        \mathbf{0}
    \end{bmatrix}

where :math:`g_z` is the normal gravity at the :math:`\zeta` nodes, and the forcing potential :math:`\boldsymbol{\zeta}_{p} = \boldsymbol{\zeta}_{eq} + \boldsymbol{\zeta}_{SAL}`, with :math:`\boldsymbol{\zeta}_{SAL}` set to zero if the SAL elevations are not prescribed.

:math:`\mathbf{M}_u` and :math:`\mathbf{M}_v` are masks of the valid transport nodes.
The diagonal blocks in the momentum equations contain the drag and viscous terms:

.. math::
    :label: 1.12
    :name: eq:1.12

    \mathbf{K}_u &= \mathcal{D}(\kappa_u) - \nu\boldsymbol{\nabla}^2_u\\
    \mathbf{K}_v &= \mathcal{D}(\kappa_v) - \nu\boldsymbol{\nabla}^2_v

The off-diagonal blocks in the momentum equations contain the :ref:`Coriolis terms <eq:1.13>` and :ref:`pressure gradient terms <eq:1.14>`:

.. math::
    :label: 1.13
    :name: eq:1.13

    \mathbf{C}_{uv} &= -\mathcal{D}(w_u)^{-1}\,\mathbf{B}_{uv}\,\mathcal{D}(w_v)\\
    \mathbf{C}_{vu} &= \mathcal{D}(w_v)^{-1}\,\mathbf{B}_{uv}^\mathsf{T}\,\mathcal{D}(w_u)\\
    \mathbf{B}_{uv} &= \frac{1}{2}\left[\mathcal{D}(f_u)\mathbf{A}_{vu} + \mathbf{A}_{vu}\mathcal{D}(f_v)\right]

where :math:`w_u = \sqrt{A_u/H_u}` and :math:`w_v = \sqrt{A_v/H_v}` are weights to make the Coriolis operators antisymmetric in terms of kinetic energy.
This is to try to limit the Coriolis terms from creating or removing energy where the bathymetry varies.

.. math::
    :label: 1.14
    :name: eq:1.14

    \mathbf{P}_{u} &= \mathcal{D}(H_u)\,\mathbf{G}_x\,\mathcal{D}\left(g_z(1 - \beta)\right)\\
    \mathbf{P}_{v} &= \mathcal{D}(H_v)\,\mathbf{G}_y\,\mathcal{D}\left(g_z(1 - \beta)\right)

where gravity is evaluated at the :math:`\zeta` nodes within the gradients.
With the :ref:`summation by parts <eq:1.3>` identity between the gradient and divergence operators, the work done by the pressure gradients is then balanced by the change in potential energy, :math:`\rho g_z(1 - \beta)\zeta^2/2`, and the discrete energy budget closes even where gravity varies with latitude.

