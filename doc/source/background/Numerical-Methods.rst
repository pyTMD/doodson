.. _numerical-methods:

=================
Numerical Methods
=================

The :ref:`discretized shallow water equations <shallow-water-operator>` can be solved in either the frequency domain or the time domain.
Frequency-domain solutions are calculated directly for each constituent, but require the dynamics to be linear.
Time-domain solutions propagate all of the constituents together, and can include :ref:`nonlinear terms <nonlinear-terms>` such as quadratic bottom drag, momentum advection and finite amplitude effects.
Both methods solve for the state :math:`\mathbf{s}` at the valid (wet) nodes of the :ref:`arakawa-c-grid`.

.. _harmonic-convention:

Harmonic Convention
===================

The state for a constituent with an angular frequency :math:`\omega` is the real part of a complex oscillation:

.. math::
    :label: 2.1
    :name: eq:2.1

    \mathbf{s}(t) = \mathrm{Re}\left[\hat{\mathbf{s}}\,e^{i\omega t}\right]

For an amplitude :math:`A` and a phase lag :math:`G`, the complex harmonic constant is :math:`\hat{s} = A e^{-iG}`.

.. _frequency-domain:

Frequency-Domain Solutions
==========================

Replacing the time derivatives in the :ref:`shallow water operator <eq:1.9>` with :math:`i\omega` gives a sparse linear system for each constituent :cite:p:`Egbert:2002ge`:

.. math::
    :label: 2.2
    :name: eq:2.2

    \left(i\omega\mathbf{I} + \mathbf{L}\right)\hat{\mathbf{s}} = \hat{\mathbf{F}}

where :math:`\hat{\mathbf{F}}` is the complex :ref:`forcing <eq:1.11>` for the constituent.
As the system is linear, it is solved directly without any spin up or time stepping.

.. _open-boundaries:

Open Boundaries
===============

At the open boundary nodes, the continuity equations are replaced with prescribed elevations :cite:p:`Bennett:1976im`.
The equation for an open boundary node in the frequency domain becomes

.. math::
    :label: 2.3
    :name: eq:2.3

    \hat{\zeta} = \hat{\zeta}_{ob}

and in the time domain, it is the sum over the constituents, :math:`k`:

.. math::
    :label: 2.4
    :name: eq:2.4

    \zeta(t) = r(t)\sum_k \mathrm{Re}\left[\hat{\zeta}_{ob,k}\,p_k(t)\right]

where :math:`p_k(t)` is the :ref:`phase factor <eq:2.6>` for each constituent and :math:`r(t)` is a ramp function.

.. _time-stepping:

Time Stepping
=============

The time-domain model is propagated using a Crank-Nicolson scheme :cite:p:`Egbert:2002ge,Primeau:2007ie`:

.. math::
    :label: 2.5
    :name: eq:2.5

    \left(\mathbf{I} + \frac{\Delta t}{2}\mathbf{L}\right)\mathbf{s}^{*} =
    \left(\mathbf{I} - \frac{\Delta t}{2}\mathbf{L}\right)\mathbf{s}^{n} +
    \frac{\Delta t}{2}\left(\mathbf{F}^{n} + \mathbf{F}^{n+1}\right)

With :ref:`linear bottom drag <linear-drag>`, the drag terms are included in :math:`\mathbf{L}` and :math:`\mathbf{s}^{n+1} = \mathbf{s}^{*}`.
The matrix on the left-hand side does not vary in time, and is factorized once when the model is initialized.

.. tip::

    The Crank-Nicolson scheme averages the operator between time steps, and so :math:`\Delta t` is not limited by the gravity wave speed.
    However, :math:`\Delta t` still needs to be short enough to accurately resolve the tidal periods.

Forcing
-------

The astronomical forcing and the open boundary elevations are both evaluated using a complex phase factor for each constituent:

.. math::
    :label: 2.6
    :name: eq:2.6

    p_k(t) =
    \begin{cases}
        e^{i\omega_k t} & \text{without an epoch} \\
        f_k(t)\,e^{i\left(G_k(t) + u_k(t)\right)} & \text{with an epoch}
    \end{cases}

where :math:`G_k` is the astronomical (equilibrium) argument, and :math:`f_k` and :math:`u_k` are the :term:`nodal corrections <Nodal Corrections>` :cite:p:`Egbert:2002ge,Ray:2014fu`.
If an epoch is not set in the time-stepping model, all astronomical arguments are assumed to be zero at :math:`t = 0` and the nodal corrections are neglected.
Starting the model from rest with the full forcing can generate spurious transients, and so the forcing can optionally be linearly increased (ramped) over a time period.

.. _bottom-drag:

Bottom Drag
===========

The bottom stress on the fluid is quadratic with velocity.
For volume transports, :math:`\mathbf{U} = (U, V)`, the drag term in the momentum equations is

.. math::
    :label: 2.7
    :name: eq:2.7

    \frac{c_d\left|\mathbf{U}\right|}{D^2}\mathbf{U}

where :math:`c_d` is a non-dimensional drag coefficient :cite:p:`Bowden:1952jm`, and :math:`D` is the water column thickness.
:math:`D` is the resting depth :math:`H`, or the :ref:`total depth <eq:2.13>` when the finite amplitude terms are included.
The coefficient can be a constant or can vary spatially, such as to increase the friction beneath ice shelves :cite:p:`MacAyeal:1984gw,Smithson:1996cs`.

.. _linear-drag:

Linear
------

For linear models, the drag is approximated using a characteristic velocity, :math:`u_{rms}`:

.. math::
    :label: 2.8
    :name: eq:2.8

    \kappa = \frac{c_d\,u_{rms}}{H}

The characteristic velocity can be a constant, or can be calculated from a solution by summing over the constituents:

.. math::
    :label: 2.9
    :name: eq:2.9

    u_{rms}^2 = \frac{1}{2 H^2}\sum_k\left(\left|\hat{U}_k\right|^2 + \left|\hat{V}_k\right|^2\right)

:py:meth:`doodson.BaseModel.linearized_drag` updates :math:`\kappa` from a solution, and can be iterated along with the frequency-domain solver.

.. _implicit-drag:

Implicit
--------

As a default, the time-domain model applies the quadratic drag to the transports in a separate (split-implicit) step:

.. math::
    :label: 2.10
    :name: eq:2.10

    U^{n+1} = \frac{U^{*}}{1 + \Delta t\,c_d\left|\mathbf{U}^{*}\right|/D^2}

This will reduce the magnitude of the transports in an attempt to not generate instabilities in shallow water.

.. _explicit-drag:

Explicit
--------

Alternatively, the quadratic drag can be calculated with the transports at the previous time step and added to the right-hand side of :ref:`Equation 2.5 <eq:2.5>` as :math:`\Delta t\,\mathbf{N}^{n}`, where

.. math::
    :label: 2.11
    :name: eq:2.11

    \mathbf{N}_U = -\frac{c_d\left|\mathbf{U}\right|}{D^2}U

.. warning::

    Explicit drag can be unstable where the water is shallow or the currents are strong, as the drag rate times :math:`\Delta t` can become large.
    It is important to ramp up the forcing when using an explicit scheme to not generate large instabilities at model startup.

.. _nonlinear-terms:

Nonlinear Terms
===============

The time-domain model can include the nonlinear terms of the shallow water equations, which generate overtides and compound tides (e.g. M4 and MS4) directly from the forced constituents.
The nonlinear tendencies of the momentum equations are

.. math::
    :label: 2.12
    :name: eq:2.12

    \mathbf{N}_U &= -\frac{\partial}{\partial x}\left(\frac{U^2}{D}\right) - \frac{\partial}{\partial y}\left(\frac{UV}{D}\right)
        - \zeta\frac{\partial}{\partial x}\left[g(1 - \beta)\zeta\right] + \zeta\frac{\partial}{\partial x}\left(g\zeta_{p}\right)
        - \frac{c_d\left|\mathbf{U}\right|}{D^2}U \\
    \mathbf{N}_V &= -\frac{\partial}{\partial x}\left(\frac{UV}{D}\right) - \frac{\partial}{\partial y}\left(\frac{V^2}{D}\right)
        - \zeta\frac{\partial}{\partial y}\left[g(1 - \beta)\zeta\right] + \zeta\frac{\partial}{\partial y}\left(g\zeta_{p}\right)
        - \frac{c_d\left|\mathbf{U}\right|}{D^2}V

and are zero for the continuity equation, which is linear in terms of the transports.
The terms are, in order, the momentum advection in flux form, the finite amplitude pressure gradients, the finite amplitude forcing by the :ref:`forcing potential <eq:1.8>` :math:`\zeta_{p} = \zeta_{eq} + \zeta_{SAL}`, and the :ref:`explicit quadratic drag <explicit-drag>`.
Each term can be included separately (``advection``, ``finite_amplitude`` and ``bottom_drag='explicit'``).

The finite amplitude terms account for the change in the water column thickness with the tide.
Together with the linear terms, the pressure gradients and forcing become :math:`D\,\nabla[g(1 - \beta)\zeta]` and :math:`D\,\nabla(g\zeta_{p})` for the total depth

.. math::
    :label: 2.13
    :name: eq:2.13

    D = \max\left(H + \zeta,\ D_{min}\right)

which is limited to the minimum depth (``min_depth``) at the valid nodes.
With the finite amplitude terms, the total depth is used for the momentum advection and the quadratic drag.
Otherwise, :math:`D = H` and the finite amplitude pressure gradients and forcing are excluded.

.. note::

    With :math:`D = H`, the nonlinear terms (other than drag) are quadratic in the state, and so the M2 tide alone only generates M4 (and a mean flow).
    With the total depth, the momentum advection also includes higher-order terms, such as :math:`U^2\zeta/H^2`, which can generate M6 from M2 directly.

On the :ref:`arakawa-c-grid`, the elevations are averaged to the transport nodes, :math:`\frac{1}{2}(\mathbf{I} + \mathbf{S}_W)\boldsymbol{\zeta}` and :math:`\frac{1}{2}(\mathbf{I} + \mathbf{S}_S)\boldsymbol{\zeta}`, and the gradients use the :ref:`gradient operators <eq:1.2>` with gravity at the :math:`\zeta` nodes, matching the :ref:`linear pressure gradients <eq:1.14>`.
For the momentum advection, the normal fluxes, :math:`U^2/D` and :math:`V^2/D`, are calculated at the :math:`\zeta` nodes by averaging the transports from the faces of each cell.
At open boundary cells, only the interior faces are used.
The cross fluxes, :math:`UV/D`, are calculated at the cell corners, using the average total depth of the neighboring wet cells, and are differenced to the :math:`U` nodes in the :math:`y` direction and the :math:`V` nodes in the :math:`x` direction.

.. _explicit-integration:

Explicit Integration
--------------------

The nonlinear terms are not included in the factorized matrix, and are integrated explicitly with the time step of the linear terms.
The integration scheme is set with ``integration_scheme``.

Adams-Bashforth
^^^^^^^^^^^^^^^

The nonlinear terms are evaluated with the state and forcing potential at the previous time step, and are added to the right-hand side of :ref:`Equation 2.5 <eq:2.5>` as :math:`\Delta t\,\boldsymbol{\psi}^{n}`.
The terms are integrated with an Adams-Bashforth scheme of first, second or third order (``AB1``, ``AB2`` or ``AB3``) :cite:p:`Durran:1991ct`:

.. math::
    :label: 2.14
    :name: eq:2.14

    \boldsymbol{\psi}^{n} =
    \begin{cases}
        \mathbf{N}^{n} & \text{AB1} \\
        \frac{1}{2}\left(3\mathbf{N}^{n} - \mathbf{N}^{n-1}\right) & \text{AB2} \\
        \frac{1}{12}\left(23\mathbf{N}^{n} - 16\mathbf{N}^{n-1} + 5\mathbf{N}^{n-2}\right) & \text{AB3}
    \end{cases}

The first time steps use the lower-order schemes until the previous terms are available.

Predictor-Corrector
^^^^^^^^^^^^^^^^^^^

With the predictor-corrector scheme (``PC``), each time step is solved twice :cite:p:`Shchepetkin:2005eh`.
The predictor is the second-order Adams-Bashforth step, which gives a provisional state :math:`\tilde{\mathbf{s}}^{n+1}`.
The nonlinear terms are then evaluated with the provisional state and the forcing potential at the end of the time step, :math:`\tilde{\mathbf{N}}^{n+1}`, and the time step is solved again with the trapezoidal average of the terms:

.. math::
    :label: 2.15
    :name: eq:2.15

    \boldsymbol{\psi}^{n} = \frac{1}{2}\left(\mathbf{N}^{n} + \tilde{\mathbf{N}}^{n+1}\right)

The trapezoidal average is roughly consistent with the Crank-Nicolson treatment of the linear terms.
The boundary conditions, the :ref:`implicit drag <implicit-drag>` and the wetting and drying adjustments (``wetting_drying``) are applied after both solves.

.. warning::

    Unlike the linear terms, the explicit nonlinear terms are limited by stability.
    The time step needs to be short enough that the currents do not cross a grid cell in a single step, :math:`|u|\Delta t \ll \Delta x`.
    The second-order Adams-Bashforth scheme is weakly unstable for purely oscillatory terms, while the third-order scheme is stable for sufficiently short time steps :cite:p:`Durran:1991ct`.

.. _forward-harmonic-analysis:

Harmonic Analysis
=================

Harmonic constants can be estimated from a time-domain run without having to store the full set of model states.
While recording, the normal equations are accumulated at each time step for a set of basis functions: a constant, and the real and imaginary parts of the :ref:`phase factor <eq:2.6>` for each constituent:

.. math::
    :label: 2.16
    :name: eq:2.16

    \mathbf{s}(t) \approx \mathbf{a}_0 + \sum_k\left(\mathbf{a}_k\,\mathrm{Re}\left[p_k(t)\right] + \mathbf{b}_k\,\mathrm{Im}\left[p_k(t)\right]\right)

The least-squares coefficients are converted to harmonic constants following the :ref:`harmonic convention <harmonic-convention>`:

.. math::
    :label: 2.17
    :name: eq:2.17

    \hat{\mathbf{s}}_k = \mathbf{a}_k - i\,\mathbf{b}_k

.. note::

    Initial transients should be allowed to decay before recording, and the recorded period should be long enough to separate the constituents.
    Following the Rayleigh criterion, a record of length :math:`T` separates constituents :math:`j` and :math:`k` when :math:`|\omega_j - \omega_k|\,T \geq 2\pi`.
    For example, separating K1 from P1 and S2 from K2 requires 182.6 days, and separating K1 from S1 requires 365.2 days.
    Constituents that cannot be separated, or that are generated by the nonlinear terms but are not included in the analysis, will contaminate the estimated harmonic constants.
