.. _overtides:

==========================
Overtides & Compound Tides
==========================

Overtides and :term:`compound tides <Compound Tide>` are :term:`shallow-water tides <Shallow-water Tide>` that are not forced directly by the astronomical tide generating potential.
They are generated within the ocean by the :ref:`nonlinear terms <nonlinear-terms>` of the shallow water equations, which transfer energy from the astronomically forced (parent) constituents to new frequencies :cite:p:`LeProvost:1985ch,Pugh:2014di`.
Overtides are harmonics of a single parent constituent (e.g. M4, M6 and M8 from M2), and compound tides are combinations of two or more parent constituents (e.g. MS4 from M2 and S2, and MK3 from M2 and K1).
The nonlinear terms scale with the ratio of the tidal amplitude to the water depth and with the strength of the currents, and so overtides are typically small in the deep ocean but can be large in shallow seas, estuaries and beneath ice shelves.

.. _overtide-generation:

Generation
==========

For a state that is the sum of :ref:`harmonic constituents <harmonic-convention>`, the product of two constituents :math:`j` and :math:`k` contains oscillations at both the sum and the difference of their frequencies:

.. math::
    :label: 3.1
    :name: eq:3.1

    \mathrm{Re}\left[\hat{a}\,e^{i\omega_j t}\right]\mathrm{Re}\left[\hat{b}\,e^{i\omega_k t}\right] =
    \frac{1}{2}\mathrm{Re}\left[\hat{a}\,\hat{b}\,e^{i(\omega_j + \omega_k)t}\right] +
    \frac{1}{2}\mathrm{Re}\left[\hat{a}\,\hat{b}^{*}\,e^{i(\omega_j - \omega_k)t}\right]

where :math:`^{*}` is the complex conjugate.
Each of the :ref:`nonlinear tendencies <eq:2.12>` generates a different set of frequencies from the parent constituents:

Momentum Advection and Finite Amplitude Terms
    With :math:`D = H`, the momentum advection (:math:`\nabla\cdot(\mathbf{U}\mathbf{U}/H)`) and the finite amplitude pressure gradients (:math:`g\zeta\nabla\zeta`) are quadratic in the state.
    They generate the even harmonics and the sum frequencies of the parents (e.g. M4, MS4 and MN4), as well as the difference frequencies (e.g. MSf and Mf) and a steady (Z0) residual circulation (mean flow).
    With :math:`D = H + \zeta`, the advection includes higher order terms that can generate additional harmonics.

Quadratic Bottom Drag
    The drag term, :math:`c_d|\mathbf{U}|\mathbf{U}/D^2`, is not a polynomial of the state.
    For a rectilinear current with a single constituent, :math:`u = u_0\cos\theta`, the drag can be expanded as a Fourier series with only odd harmonics :cite:p:`LeProvost:1985ch`:

    .. math::
        :label: 3.2
        :name: eq:3.2

        |u|u = u_0^2\left(\frac{8}{3\pi}\cos\theta + \frac{8}{15\pi}\cos 3\theta - \frac{8}{105\pi}\cos 5\theta + \cdots\right)

    This makes drag the main source of the odd overtides of M2 (e.g. M6 and M10), and of the compound tides at :math:`2\omega_j \pm \omega_k` (e.g. 2MS6, 2MN6 and 2SM2).
    The first term is the part that is retained by the :ref:`linearized drag <linear-drag>`.
    With :math:`D = H + \zeta`, the :math:`1/D^2` dependence of the drag can also generate even harmonics.

.. note::

    Both the :ref:`implicit <implicit-drag>` and the :ref:`explicit <explicit-drag>` quadratic drag schemes generate overtides.
    The :ref:`linear drag <linear-drag>` does not.

.. _compound-tide-table:

Compound Tide Definitions
=========================

WIthin ``doodson``, the compound tides are defined in a `JSON database <../../../../doodson/data/compound-tides.json>`_ as integer multiples, :math:`n_k`, of the parent constituents.

.. code-block:: json

    {
        "ms4": {"m2": 1, "s2": 1},
        "2ms6": {"m2": 2, "s2": 1},
        "2sm2": {"m2": -1, "s2": 2}
    }

The angular frequency of a compound tide is the sum of the multiples of the parent frequencies:

.. math::
    :label: 3.3
    :name: eq:3.3

    \omega = \sum_k n_k\,\omega_k

and the :term:`nodal corrections <Nodal Corrections>` follow from the corrections of the parent constituents:

.. math::
    :label: 3.4
    :name: eq:3.4

    f = \prod_k f_k^{|n_k|} \qquad u = \sum_k n_k\,u_k

Overtides and compound tides have no direct astronomical forcing, and so the generating potential for each is zero.

.. _overtides-time-domain:

Time-Domain Solutions
=====================

The time-domain :py:class:`doodson.ForwardModel` generates the overtides and compound tides directly when the nonlinear terms are included (``advection``, ``finite_amplitude``, and ``bottom_drag='implicit'`` or ``'explicit'``).
To estimate the harmonic constants of the overtides, the overtides are added to the list of model constituents along with the parent constituents.
Only the parent constituents are forced by the astronomical potential, but all of the constituents are included as basis functions in the :ref:`harmonic analysis <eq:2.15>`.

Record Length
-------------

Following the :ref:`Rayleigh criterion <forward-harmonic-analysis>`, the record needs to be long enough to separate the overtides from each other, which is the same as the separation of their parent constituents.
For example, separating MS4 from M4 requires the same record length as separating S2 from M2 (14.77 days), and separating MN4 from M4 requires the same as separating N2 from M2 (27.55 days).
Compound tides that are generated by the model but are not included in the analysis will contaminate the estimated harmonic constants of nearby frequencies.

.. _overtides-considerations:

Considerations
==============

- The overtides depend on the squares (or higher powers) of the parent solutions, and so errors in the parent amplitudes and phases are amplified in the overtides.
- The overtides have shorter wavelengths than their parents (half for M4, a third for M6), and require a finer grid to resolve.
- The overtides are most sensitive to the bathymetry in the shallowest regions of the model, and to the minimum water column thickness.
- When using quadratic drag, the drag coefficient controls both the damping of the parents and the generation of the odd overtides.
