.. _numerical-methods:

=================
Numerical Methods
=================

The :ref:`discretized shallow water equations <shallow-water-operator>` can be solved in either the frequency domain or the time domain.
Frequency-domain solutions are calculated directly for each constituent, but require the dynamics to be linear.
Time-domain solutions propagate all of the constituents together, and can include nonlinear terms such as quadratic bottom drag.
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
If an epoch is not set in in the time-stepping model, all astronomical arguments assumed to be zero at :math:`t = 0` and the nodal corrections are neglected.
Starting the model from rest with the full forcing can generate spurious transients, and so the forcing can optionally be linearly increased (ramped) over a time period.

.. _bottom-drag:

Bottom Drag
===========

The bottom stress on the fluid is quadratic with velocity.
For volume transports, :math:`\mathbf{U} = (U, V)`, the drag term in the momentum equations is

.. math::
    :label: 2.7
    :name: eq:2.7

    \frac{c_d\left|\mathbf{U}\right|}{H^2}\mathbf{U}

where :math:`c_d` is a non-dimensional drag coefficient :cite:p:`Bowden:1952jm`.
The coefficient can be a constant or can vary spatially, such as to increase the friction beneath ice shelves.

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

    U^{n+1} = \frac{U^{*}}{1 + \Delta t\,c_d\left|\mathbf{U}^{*}\right|/H^2}

This will reduce the magnitude of the transports in an attempt to not generate instabilities in shallow water.

.. _explicit-drag:

Explicit
--------

Alternatively, the quadratic drag can be calculated with the transports at the previous time step and added to the right-hand side of :ref:`Equation 2.5 <eq:2.5>` as :math:`\Delta t\,\mathbf{N}^{n}`, where

.. math::
    :label: 2.11
    :name: eq:2.11

    \mathbf{N}_U = -\frac{c_d\left|\mathbf{U}\right|}{H^2}U

.. warning::

    Explicit drag can be unstable where the water is shallow or the currents are strong, as the drag rate times :math:`\Delta t` can become large.
    It is important to ramp up the forcing when using an explicit scheme to not generate large instabilities at model startup.

.. _forward-harmonic-analysis:

Harmonic Analysis
=================

Harmonic constants can be estimated from a time-domain run without having to store the full set of model states.
While recording, the normal equations are accumulated at each time step for a set of basis functions: a constant, and the real and imaginary parts of the :ref:`phase factor <eq:2.6>` for each constituent:

.. math::
    :label: 2.12
    :name: eq:2.12

    \mathbf{s}(t) \approx \mathbf{a}_0 + \sum_k\left(\mathbf{a}_k\,\mathrm{Re}\left[p_k(t)\right] + \mathbf{b}_k\,\mathrm{Im}\left[p_k(t)\right]\right)

The least-squares coefficients are converted to harmonic constants following the :ref:`harmonic convention <harmonic-convention>`:

.. math::
    :label: 2.13
    :name: eq:2.13

    \hat{\mathbf{s}}_k = \mathbf{a}_k - i\,\mathbf{b}_k

.. note::

    Initial transients should be allowed to decay before recording, and the recorded period should be long enough to separate the constituents.
