
==========================
Finite-Difference Modeling
==========================

Hydrodynamic modeling constructs tidal fields by solving the equations of motion for a fluid layer forced by the tide-generating potential.

.. _arakawa-c-grid:

Arakawa C-Grid
==============

For finite-difference models, the equations are discretized on a grid :cite:p:`Egbert:2002ge,Primeau:2007ie`.
Arakawa C-grids stagger the elevation and transport nodes, with elevations :math:`\zeta` located at the cell centers, :math:`U` transports are located on the western faces, and :math:`V` transports are located on the southern faces.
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
    :label: 11.1
    :name: eq:11.1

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
    :label: 11.2
    :name: eq:11.2

    \mathbf{G}_x &= \mathcal{D}\left(\Delta x_u\right)^{-1}\left(\mathbf{I} - \mathbf{S}_W\right)\\
    \mathbf{G}_y &= \mathcal{D}\left(\Delta y_v\right)^{-1}\left(\mathbf{I} - \mathbf{S}_S\right)

Divergence
----------

The divergence of the transports at the :math:`\zeta` nodes uses a finite volume form, where the net flux through the faces of each cell is divided by the area of the cell, :math:`A_z = \Delta x_z \Delta y_z`:

.. math::
    :label: 11.3
    :name: eq:11.3

    \mathbf{D}_x &= \mathcal{D}\left(A_z\right)^{-1}\left(\mathbf{S}_E - \mathbf{I}\right)\mathcal{D}\left(\Delta y_u\right)\\
    \mathbf{D}_y &= \mathcal{D}\left(A_z\right)^{-1}\left(\mathbf{S}_N - \mathbf{I}\right)\mathcal{D}\left(\Delta x_v\right)

Averaging
---------

The Coriolis terms couple each transport component to the *other* component, which is not located at the same node on a C-grid.
:math:`V` is interpolated to the :math:`U` nodes (and vice versa) by averaging the four surrounding nodes:

.. math::
    :label: 11.4
    :name: eq:11.4

    \mathbf{A}_{vu} &= \frac{1}{4}\left(\mathbf{I} + \mathbf{S}_W + \mathbf{S}_N + \mathbf{S}_N\mathbf{S}_W\right)\\
    \mathbf{A}_{uv} &= \frac{1}{4}\left(\mathbf{I} + \mathbf{S}_E + \mathbf{S}_S + \mathbf{S}_S\mathbf{S}_E\right)

Laplacian
---------

The viscous terms use the five-point Laplacian with the local step sizes at each transport node:

.. math::
    :label: 11.5
    :name: eq:11.5

    \boldsymbol{\nabla}^2_u &= \mathcal{D}\left(\Delta x_u\right)^{-2}\left(\mathbf{S}_E + \mathbf{S}_W - 2\mathbf{I}\right) + \mathcal{D}\left(\Delta y_u\right)^{-2}\left(\mathbf{S}_N + \mathbf{S}_S - 2\mathbf{I}\right)\\
    \boldsymbol{\nabla}^2_v &= \mathcal{D}\left(\Delta x_v\right)^{-2}\left(\mathbf{S}_E + \mathbf{S}_W - 2\mathbf{I}\right) + \mathcal{D}\left(\Delta y_v\right)^{-2}\left(\mathbf{S}_N + \mathbf{S}_S - 2\mathbf{I}\right)

.. _shallow-water-equations:

Shallow Water Equations
=======================

Ocean tides have horizontal scales that are much larger than the depth of the ocean.
Under this approximation, the barotropic tide can be described by the linearized shallow water equations for the volume transports :math:`U` and :math:`V` (m\ :sup:`2`/s) and the elevation :math:`\zeta` (m) :cite:p:`Egbert:2002ge,Robertson:1998kf`:

.. math::
    :label: 11.6
    :name: eq:11.6

    \frac{\partial U}{\partial t} - fV + gH(1 - \beta)\frac{\partial\zeta}{\partial x} + \kappa U - \nu\nabla^2 U &= gH\frac{\partial\zeta_{eq}}{\partial x} \\
    \frac{\partial V}{\partial t} + fU + gH(1 - \beta)\frac{\partial\zeta}{\partial y} + \kappa V - \nu\nabla^2 V &= gH\frac{\partial\zeta_{eq}}{\partial y}

.. math::
    :label: 11.7
    :name: eq:11.7

    \frac{\partial\zeta}{\partial t} + \frac{\partial U}{\partial x} + \frac{\partial V}{\partial y} = 0

where:

- :math:`f = 2\Omega\cos\theta` is the Coriolis parameter at colatitude :math:`\theta`
- :math:`g` is the normal gravity at the colatitude of each node
- :math:`H` is the water column thickness
- :math:`\beta` is an approximation of the effects of :term:`load tides <Load Tide>` and ocean self-attraction
- :math:`\kappa` is a linear bottom drag coefficient (1/s)
- :math:`\nu` is the horizontal eddy viscosity (m\ :sup:`2`/s)
- :math:`\zeta_{eq}` is the :term:`equilibrium tide <Equilibrium Theory>` elevation

The :ref:`first two equations <eq:11.6>` are the momentum equations, which balance the acceleration of the fluid with the Coriolis force, the pressure gradient, friction and the astronomical forcing.
The :ref:`third equation <eq:11.7>` is the continuity equation, which conserves the volume of the fluid.

.. _shallow-water-operator:

Shallow Water Operator
----------------------

The complete model state is a single vector :math:`\mathbf{s} = [\mathbf{U}, \mathbf{V}, \boldsymbol{\zeta}]^\mathsf{T}`.
The discrete form of :ref:`Equations 11.6 <eq:11.6>` and :ref:`11.7 <eq:11.7>` can then be written as

.. math::
    :label: 11.8
    :name: eq:11.8

    \frac{d\mathbf{s}}{dt} + \mathbf{L}\mathbf{s} = \mathbf{F}

where :math:`\mathbf{L}` is a :math:`3\times 3` block operator:

.. math::
    :label: 11.9
    :name: eq:11.9

    \mathbf{L} =
    \begin{bmatrix}
        \mathbf{M}_u\mathbf{K}_u\mathbf{M}_u & \mathbf{M}_u\mathbf{C}_{uv}\mathbf{M}_v & \mathbf{M}_u\mathcal{D}(c_u^2)\mathbf{G}_x \\
        \mathbf{M}_v\mathbf{C}_{vu}\mathbf{M}_u & \mathbf{M}_v\mathbf{K}_v\mathbf{M}_v & \mathbf{M}_v\mathcal{D}(c_v^2)\mathbf{G}_y \\
        \mathbf{D}_x\mathbf{M}_u & \mathbf{D}_y\mathbf{M}_v & \mathbf{0}
    \end{bmatrix}

and :math:`\mathbf{F}` is a vector of the right-hand-side terms:

.. math::
    :label: 11.10
    :name: eq:11.10

    \mathbf{F} =
    \begin{bmatrix}
        \mathcal{D}(g_uH_u)\,\mathbf{G}_x\,\boldsymbol{\zeta}_{eq} \\
        \mathcal{D}(g_vH_v)\,\mathbf{G}_y\,\boldsymbol{\zeta}_{eq} \\
        \mathbf{0}
    \end{bmatrix}

:math:`\mathbf{M}_u` and :math:`\mathbf{M}_v` are masks of the valid transport nodes.
The diagonal blocks in the momentum equations contain the drag and viscous terms:

.. math::
    :label: 11.11
    :name: eq:11.11

    \mathbf{K}_u &= \mathcal{D}(\kappa_u) - \nu\boldsymbol{\nabla}^2_u\\
    \mathbf{K}_v &= \mathcal{D}(\kappa_v) - \nu\boldsymbol{\nabla}^2_v

The off-diagonal blocks in the momentum equations contain the :ref:`Coriolis terms <eq:11.12>` and :ref:`pressure gradient terms <eq:11.13>`:

.. math::
    :label: 11.12
    :name: eq:11.12

    \mathbf{C}_{uv} &= -\frac{1}{2}\left[\mathcal{D}(f_u)\mathbf{A}_{vu} + \mathbf{A}_{vu}\mathcal{D}(f_v)\right]\\
    \mathbf{C}_{vu} &= \frac{1}{2}\left[\mathcal{D}(f_v)\mathbf{A}_{uv} + \mathbf{A}_{uv}\mathcal{D}(f_u)\right]

.. math::
    :label: 11.13
    :name: eq:11.13

    c_u^2 &= g_uH_u(1 - \beta)\\
    c_v^2 &= g_vH_v(1 - \beta)

where :math:`c_u` and :math:`c_v` are the gravity wave speeds at each transport node.

