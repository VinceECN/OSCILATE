# -*- coding: utf-8 -*-
r"""
Tests of the steady-state analysis (:mod:`oscilate.MMS.steady_state`): forced response, backbone curve, limit
cycle and stability.

Independent references, from Nayfeh and Mook, *Nonlinear Oscillations* (1979), Section 4.1, for the Duffing
oscillator at first order (:math:`\omega = \omega_0 + \epsilon \sigma`, scaled parameters):

* **Phase and forced response**: from the modulation equations at steady state,

  .. math::
      \sin\beta = \frac{\omega_0 c a}{F}, \qquad \cos\beta = \frac{a (3 \gamma a^2 - 8 \omega_0 \sigma)}{4 F},
      \qquad \sigma = \frac{3 \gamma}{8 \omega_0} a^2 \pm \sqrt{\frac{F^2}{4 \omega_0^2 a^2} - \frac{c^2}{4}},
      \qquad F^2 = \omega_0^2 c^2 a^2 + \frac{a^2}{16} (3 \gamma a^2 - 8 \omega_0 \sigma)^2.

  For the linear oscillator (:math:`\gamma = 0`): :math:`a^2 = F^2 / (\omega_0^2 (c^2 + 4 \sigma^2))`.

* **Backbone curve**: :math:`\omega = \omega_0 + 3 \epsilon \gamma a^2 / (8 \omega_0)` at first order, and at
  second order, with :math:`a` the amplitude of the leading-order solution,
  :math:`\omega = \omega_0 + 3 \epsilon \gamma a^2 / (8 \omega_0) - 15 \epsilon^2 \gamma^2 a^4 / (256 \omega_0^3)`.
  In terms of the maximum displacement :math:`X`, from the expansion of the exact period of the free
  oscillator (elliptic integral, :math:`\lambda = \epsilon \gamma X^2 / \omega_0^2`):
  :math:`\omega = \omega_0 (1 + 3 \lambda / 8 - 21 \lambda^2 / 256)`. Unlike :math:`a`, whose definition depends
  on the form of the MMS at second order, :math:`X` is physical: both forms must give it.

* **Stability** of the forced response, in polar coordinates :math:`(a, \beta)`: on the solution, the Jacobian
  of :math:`(\dot{a}, \dot{\beta})` is

  .. math::
      J = \epsilon \begin{pmatrix}
          -c/2 & -\sigma a + 3 \gamma a^3 / (8 \omega_0) \\
          \sigma / a - 9 \gamma a / (8 \omega_0) & -c/2
          \end{pmatrix},

  of trace :math:`-\epsilon c` and determinant :math:`\epsilon^2 [c^2/4 + (\sigma - 3 \gamma a^2 / (8 \omega_0))
  (\sigma - 9 \gamma a^2 / (8 \omega_0))]`. The bifurcation curves (det = 0) are the roots in :math:`\sigma` of
  this quadratic.

* **Cartesian coordinates** :math:`p = a \cos\beta`, :math:`q = a \sin\beta`:

  .. math::
      \dot{p} = \epsilon \left( -\frac{c}{2} p - \sigma q + \frac{3 \gamma}{8 \omega_0} q (p^2 + q^2) \right),
      \qquad
      \dot{q} = \epsilon \left( -\frac{c}{2} q + \sigma p - \frac{3 \gamma}{8 \omega_0} p (p^2 + q^2)
      + \frac{F}{2 \omega_0} \right).

  The Jacobians in the two coordinate systems are similar at a fixed point: the trace and the determinant
  obtained through the Cartesian coordinates and rewritten in polar ones must equal those of the polar
  analysis (internal consistency, also at second order).

* **Limit cycle of the Van der Pol oscillator**: :math:`a = 2`, :math:`\omega = \omega_0`.
"""

#%% Imports
import copy

import pytest
from sympy import Abs, Matrix, Symbol, cos, expand, series, simplify, sin, sqrt

from oscilate.MMS.mms import cartesian_to_polar

#%% Parameters of the tests
FORMS           = ("oscillator", "complex")   # forms of the MMS, see the fixture `duffing` of conftest.py
COORDINATES     = ("polar", "cartesian")      # coordinates of the stability analysis
NE_FIRST_ORDER  = 1                           # truncation order of the first-order tests
NE_SECOND_ORDER = 2                           # truncation order of the second-order tests


#%% Helpers
def _is_zero(expression):
    """
    Check that a symbolic expression simplifies to zero.

    Parameters
    ----------
    expression : sympy.Expr
        Expression to check, typically the difference between a result and its reference.

    Returns
    -------
    is_zero : bool
        True if :func:`sympy.simplify` reduces `expression` to 0.
    """
    return simplify(expression) == 0


def _reference_determinant(system):
    """
    Determinant of the Jacobian on the forced response of the Duffing oscillator at first order (Nayfeh).

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).

    Returns
    -------
    det : sympy.Expr
        eps^2 [c^2/4 + (sigma - 3 gamma a^2 / (8 omega0)) (sigma - 9 gamma a^2 / (8 omega0))].
    """
    a, sigma, omega0, gamma = system.a, system.sigma, system.omega0, system.gamma
    return system.eps**2*(system.c**2/4 + (sigma - 3*gamma*a**2/(8*omega0))*(sigma - 9*gamma*a**2/(8*omega0)))


def _omega_of_xmax(system, X):
    r"""
    Backbone curve of a second-order analysis, written in terms of the maximum displacement.

    The maximum displacement on the backbone curve is :math:`X = a + \epsilon k a^3 + O(\epsilon^2)`. It is
    inverted to first order, :math:`a = X - \epsilon k X^3`, and substituted in the backbone curve, which is
    then expanded to second order in :math:`\epsilon`.

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed at second order (see :func:`conftest._build_duffing`).
    X : sympy.Symbol
        Maximum displacement.

    Returns
    -------
    omega : sympy.Expr
        Frequency on the backbone curve, as a function of `X`, to second order in :math:`\epsilon`.
    """

    # Maximum displacement on the backbone curve, to first order
    xmax = system.ss.sol_bbc.xmax.subs(system.mms.omega, system.ss.sol_bbc.omega)
    xmax = expand(series(xmax, system.eps, 0, 2).removeO())
    k_a3 = xmax.coeff(system.eps)

    # Inversion a(X), and backbone curve omega(X)
    a_of_X = X - system.eps*k_a3.subs(system.a, X)
    omega  = system.ss.sol_bbc.omega.subs(system.a, a_of_X)
    return series(omega, system.eps, 0, 3).removeO()


#%% Duffing oscillator: phase and forced response
@pytest.mark.parametrize("form", FORMS)
def test_duffing_phase(duffing, form):
    """
    sin(beta) and cos(beta) on the forced response, as functions of a and sigma (Nayfeh), with both forms.
    """
    system = duffing(form, NE_FIRST_ORDER)
    a, F, omega0 = system.a, system.F, system.omega0
    sin_phase, cos_phase = system.ss.sol_forced.sin_phase, system.ss.sol_forced.cos_phase
    assert sin_phase[0] == sin(system.beta)
    assert cos_phase[0] == cos(system.beta)
    assert _is_zero(sin_phase[1] - omega0*system.c*a/F)
    assert _is_zero(cos_phase[1] - a*(3*system.gamma*a**2 - 8*omega0*system.sigma)/(4*F))


@pytest.mark.parametrize("form", FORMS)
def test_duffing_forced_response_first_order(duffing, form):
    """
    First-order forced response of the Duffing oscillator (Nayfeh): the two branches sigma(a), with both forms.
    """
    system = duffing(form, NE_FIRST_ORDER)
    a, omega0 = system.a, system.omega0
    backbone  = 3*system.gamma/(8*omega0)*a**2
    radical   = sqrt(system.F**2/(4*omega0**2*a**2) - system.c**2/4)
    references = [backbone - radical, backbone + radical]

    branches = system.ss.sol_forced.sigma
    assert len(branches) == len(references)
    for reference in references:
        assert any(_is_zero(branch - reference) for branch in branches), f"Branch {reference} not found."


@pytest.mark.parametrize("form", FORMS)
def test_duffing_forcing_amplitude(duffing, form):
    """
    Forcing amplitude F(a, sigma) on the forced response (Nayfeh), with both forms. F is returned as
    Abs(sqrt(...)) of a sum of squares: the Abs is removed before squaring (sympy cannot tell the sum is
    positive).
    """
    system = duffing(form, NE_FIRST_ORDER)
    a, omega0 = system.a, system.omega0
    reference_F2 = omega0**2*system.c**2*a**2 + a**2*(3*system.gamma*a**2 - 8*omega0*system.sigma)**2/16
    F = system.ss.sol_forced.F.replace(Abs, lambda argument: argument)
    assert _is_zero(F**2 - reference_F2)


def test_duffing_amplitude_not_solved(duffing):
    """
    For the Duffing oscillator, the equation on a^2 is cubic: a^2(sigma) is not computed.
    """
    assert duffing("oscillator", NE_FIRST_ORDER).ss.sol_forced.a2 is None


def test_linear_forced_response(linear):
    """
    Linear oscillator: sigma = +/- sqrt(F^2 - omega0^2 c^2 a^2) / (2 omega0 a).
    """
    a, omega0 = linear.a, linear.omega0
    radical   = sqrt(linear.F**2 - omega0**2*linear.c**2*a**2)/(2*omega0*a)
    branches  = linear.ss.sol_forced.sigma
    assert len(branches) == 2
    for reference in (-radical, radical):
        assert any(_is_zero(branch - reference) for branch in branches)


@pytest.mark.xfail(strict=True, reason="solve_a only solves equations with a^4 terms; the linear equation in a^2 "
                                       "of the linear oscillator is not solved (dev/todo.md, 4.5)")
def test_linear_amplitude(linear):
    """
    Linear oscillator: a^2 = F^2 / (omega0^2 (c^2 + 4 sigma^2)).
    """
    reference = linear.F**2/(linear.omega0**2*(linear.c**2 + 4*linear.sigma**2))
    a2 = linear.ss.sol_forced.a2
    assert a2 is not None
    assert any(_is_zero(solution - reference) for solution in a2)


#%% Duffing oscillator: backbone curve
@pytest.mark.parametrize("form", FORMS)
def test_duffing_backbone_first_order(duffing, form):
    """
    First-order backbone curve of the Duffing oscillator (Nayfeh), with both forms.
    """
    system = duffing(form, NE_FIRST_ORDER)
    reference = system.omega0 + system.eps*3*system.gamma/(8*system.omega0)*system.a**2
    assert _is_zero(system.ss.sol_bbc.omega - reference)


def test_duffing_backbone_second_order(duffing):
    """
    Second-order backbone curve of the Duffing oscillator in terms of the leading-order amplitude a (Nayfeh).
    Only for the oscillator form, where a has the same definition as in Nayfeh.
    """
    system = duffing("oscillator", NE_SECOND_ORDER)
    gamma, omega0, eps, a = system.gamma, system.omega0, system.eps, system.a
    reference = (omega0 + eps*3*gamma/(8*omega0)*a**2
                 - eps**2*15*gamma**2/(256*omega0**3)*a**4)
    assert _is_zero(system.ss.sol_bbc.omega - reference)


@pytest.mark.parametrize("form", FORMS)
def test_duffing_backbone_second_order_xmax(duffing, form):
    """
    Second-order backbone curve of the Duffing oscillator in terms of the maximum displacement X, against the
    expansion of the exact period. Both forms must agree, although they give different omega(a).
    """
    system = duffing(form, NE_SECOND_ORDER)
    gamma, omega0, eps = system.gamma, system.omega0, system.eps
    X = Symbol("X", positive=True)
    reference = (omega0 + eps*3*gamma/(8*omega0)*X**2
                 - eps**2*21*gamma**2/(256*omega0**3)*X**4)
    assert _is_zero(_omega_of_xmax(system, X) - reference)


#%% Duffing oscillator: stability in polar coordinates
def test_polar_jacobian_on_the_solution(duffing, duffing_stability):
    """
    Jacobian of (da/dt, dbeta/dt) on the forced response, in polar coordinates (Nayfeh).
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    stability = duffing_stability("oscillator", NE_FIRST_ORDER, "polar").sol_forced.stab
    a, sigma, omega0, gamma, c, eps = system.a, system.sigma, system.omega0, system.gamma, system.c, system.eps
    reference = eps*Matrix([[-c/2, -sigma*a + 3*gamma*a**3/(8*omega0)],
                            [sigma/a - 9*gamma*a/(8*omega0), -c/2]])
    assert stability.analysis_coord == "polar"
    assert (stability.Jsol - reference).applyfunc(simplify) == Matrix.zeros(2, 2)


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("coord", COORDINATES)
def test_trace_and_determinant(duffing, duffing_stability, form, coord):
    """
    Trace -eps c and determinant of Nayfeh, with both forms and in both coordinates (Cartesian results rewritten
    in polar coordinates).
    """
    system = duffing(form, NE_FIRST_ORDER)
    stability = duffing_stability(form, NE_FIRST_ORDER, coord).sol_forced.stab
    assert _is_zero(stability.tr_Jsol + system.eps*system.c)
    assert _is_zero(stability.det_Jsol - _reference_determinant(system))


@pytest.mark.parametrize("coord", COORDINATES)
def test_eigenvalues(duffing, duffing_stability, coord):
    """
    Two eigenvalues, whose sum is the trace and product the determinant of Nayfeh.
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    eigenvalues = duffing_stability("oscillator", NE_FIRST_ORDER, coord).sol_forced.stab.eigvals
    assert len(eigenvalues) == 2
    assert _is_zero(eigenvalues[0] + eigenvalues[1] + system.eps*system.c)
    assert _is_zero(expand(eigenvalues[0]*eigenvalues[1]) - _reference_determinant(system))


@pytest.mark.parametrize("coord", COORDINATES)
def test_bifurcation_curves(duffing, duffing_stability, coord):
    """
    Two bifurcation curves sigma(a), roots of the determinant of Nayfeh: their sum is 3 gamma a^2 / (2 omega0)
    and their product 27 gamma^2 a^4 / (64 omega0^2) + c^2 / 4 (quadratic in sigma).
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    stability = duffing_stability("oscillator", NE_FIRST_ORDER, coord).sol_forced.stab
    a, omega0, gamma = system.a, system.omega0, system.gamma
    curves = stability.bif_sigma
    assert len(curves) == 2
    assert _is_zero(curves[0] + curves[1] - 3*gamma*a**2/(2*omega0))
    assert _is_zero(expand(curves[0]*curves[1]) - (27*gamma**2*a**4/(64*omega0**2) + system.c**2/4))


def test_no_trace_curve_for_a_constant_trace(duffing_stability):
    """
    The trace -eps c does not depend on sigma: no trace curve.
    """
    assert duffing_stability("oscillator", NE_FIRST_ORDER, "polar").sol_forced.stab.tr_sigma == []


@pytest.mark.xfail(strict=True, raises=UnboundLocalError,
                   reason="trace_curves adds to tr_sig and tr_a before defining them (dev/todo.md, 4.6)")
def test_trace_curves_of_a_trace_depending_on_sigma(duffing, duffing_stability):
    """
    A trace eps (sigma - c) vanishes on the trace curve sigma = c.
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    ss = copy.deepcopy(duffing_stability("oscillator", NE_FIRST_ORDER, "polar"))
    tr_a, tr_sigma = ss.trace_curves(system.eps*(system.sigma - system.c))
    assert tr_sigma == [system.c]


def test_block_analysis(duffing, duffing_stability):
    """
    With one oscillator, the Jacobian is a single 2x2 block: its determinant and trace are those of the Jacobian.
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    stability = duffing_stability("oscillator", NE_FIRST_ORDER, "polar", analyse_blocks=True).sol_forced.stab
    assert len(stability.blocks) == 1
    assert _is_zero(stability.blocks_det[0] - _reference_determinant(system))
    assert _is_zero(stability.blocks_tr[0] + system.eps*system.c)


#%% Duffing oscillator: polar -> Cartesian -> polar
def test_cartesian_modulation_equations(duffing, duffing_stability):
    """
    Modulation equations in Cartesian coordinates p = a cos(beta), q = a sin(beta) (Nayfeh).
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    ss = duffing_stability("oscillator", NE_FIRST_ORDER, "cartesian")
    p, q = ss.coord.p[0], ss.coord.q[0]
    omega0, gamma, c, sigma, eps = system.omega0, system.gamma, system.c, system.sigma, system.eps
    reference_fp = eps*(-c/2*p - sigma*q + 3*gamma/(8*omega0)*q*(p**2 + q**2))
    reference_fq = eps*(-c/2*q + sigma*p - 3*gamma/(8*omega0)*p*(p**2 + q**2) + system.F/(2*omega0))
    assert _is_zero(ss.sol.fp[0] - reference_fp)
    assert _is_zero(ss.sol.fq[0] - reference_fq)


@pytest.mark.parametrize("form", FORMS)
def test_cartesian_equations_back_to_polar(duffing_stability, form):
    """
    The Cartesian equations rewritten in polar coordinates give back dp/dt = da/dt cos(beta) - a dbeta/dt sin(beta)
    and dq/dt = da/dt sin(beta) + a dbeta/dt cos(beta), from the polar modulation equations.
    """
    ss = duffing_stability(form, NE_FIRST_ORDER, "cartesian")
    a, beta = ss.coord.a[0], ss.coord.beta[0]
    fa, fbeta = ss.sol.fa[0], ss.sol.fbeta[0]
    fp_polar = cartesian_to_polar(ss.sol.fp[0], ss.sub.sub_polar)
    fq_polar = cartesian_to_polar(ss.sol.fq[0], ss.sub.sub_polar)
    assert ss.coord.a[0] == a
    assert _is_zero(fp_polar - (fa*cos(beta) - fbeta*sin(beta)))
    assert _is_zero(fq_polar - (fa*sin(beta) + fbeta*cos(beta)))


def test_cartesian_determinant_before_rewriting(duffing, duffing_stability):
    """
    Determinant in Cartesian coordinates, before its rewriting in polar ones: the determinant of Nayfeh with
    a^2 = p^2 + q^2.
    """
    system = duffing("oscillator", NE_FIRST_ORDER)
    ss = duffing_stability("oscillator", NE_FIRST_ORDER, "cartesian")
    p, q = ss.coord.p[0], ss.coord.q[0]
    reference = _reference_determinant(system).subs(system.a, sqrt(p**2 + q**2))
    assert _is_zero(ss.sol_forced.stab.det_Jsolc - reference)


@pytest.mark.parametrize("form", FORMS)
@pytest.mark.parametrize("Ne", (NE_FIRST_ORDER, NE_SECOND_ORDER))
def test_polar_and_cartesian_analyses_agree(duffing_stability, form, Ne):
    """
    The trace and determinant from the Cartesian analysis, rewritten in polar coordinates, equal those of the
    polar analysis, at first and second order.
    """
    polar     = duffing_stability(form, Ne, "polar").sol_forced.stab
    cartesian = duffing_stability(form, Ne, "cartesian").sol_forced.stab
    assert cartesian.analysis_coord == "cartesian"
    assert _is_zero(polar.tr_Jsol - cartesian.tr_Jsol)
    assert _is_zero(polar.det_Jsol - cartesian.det_Jsol)


#%% Van der Pol oscillator
def test_van_der_pol_limit_cycle(van_der_pol):
    """
    Limit cycle of the Van der Pol oscillator at first order: amplitude 2, frequency omega0 (Nayfeh).
    """
    assert _is_zero(van_der_pol.ss.sol_LC.a - 2)
    assert _is_zero(van_der_pol.ss.sol_LC.omega - van_der_pol.omega0)
