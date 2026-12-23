# -*- coding: utf-8 -*-
r"""
Tests of the MMS applied to the oscillator form (:mod:`oscilate.MMS.mms_oscillator`), on the Duffing oscillator.

The steps of :meth:`apply_MMS` are checked one by one:

* **Equations at each order** ``mms.EqO``:

  - structure (internal consistency): one equation per order, no :math:`\epsilon` left once the equations are
    ordered, and their sum weighted by :math:`\epsilon^j` gives back the expanded equation;
  - form (independent reference, derived by hand as in Nayfeh and Mook, *Nonlinear Oscillations*, 1979,
    Section 4.1), with :math:`D_j = \partial / \partial t_j` and :math:`L = D_0^2 + \omega_0^2`. For
    :math:`N_e = 1` (:math:`\gamma, F, c` scaled by :math:`\epsilon`):

    .. math::
        L x_0 = 0, \qquad
        L x_1 + 2 D_0 D_1 x_0 + c D_0 x_0 + \gamma x_0^3
        - \frac{F}{2} \left( e^{\textrm{j}(\omega_0 t_0 + \sigma t_1)} + cc \right) = 0;

    for :math:`N_e = 2` (:math:`\gamma` scaled by :math:`\epsilon`, :math:`F, c` by :math:`\epsilon^2`):

    .. math::
        L x_1 + 2 D_0 D_1 x_0 + \gamma x_0^3 = 0, \qquad
        L x_2 + 2 D_0 D_1 x_1 + D_1^2 x_0 + 2 D_0 D_2 x_0 + c D_0 x_0 + 3 \gamma x_0^2 x_1
        - \frac{F}{2} \left( e^{\textrm{j}(\omega_0 t_0 + \sigma t_1)} + cc \right) = 0.

* **Solutions** (independent reference, Nayfeh): :math:`x_0 = A e^{\textrm{j}\omega_0 t_0} + cc`, secular
  condition :math:`2 \textrm{j} \omega_0 (D_1 A + c A / 2) + 3 \gamma A^2 \bar{A} - F e^{\textrm{j}\sigma t_1} / 2
  = 0`, and :math:`x_1 = \gamma A^3 e^{3 \textrm{j} \omega_0 t_0} / (8 \omega_0^2) + cc`.

* **The solutions solve the equations** (internal consistency): replacing the :math:`x_j` by the solutions
  and the :math:`D_j A` by the secular conditions, each equation reduces to 0. This checks the whole solution
  procedure (secular terms, particular solutions) at every order.
"""

#%% Imports
import pytest
from sympy import Derivative, Function, I, conjugate, exp, expand, simplify

from oscilate.sympy_functions import sub_deep

#%% Parameters of the tests
FORM            = "oscillator"   # form of the MMS tested in this file
NE_ORDERS       = (1, 2)         # truncation orders tested
NE_FIRST_ORDER  = 1              # truncation order of the first-order tests
NE_SECOND_ORDER = 2              # truncation order of the second-order tests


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
        True if :func:`sympy.simplify` reduces `expression` to 0 (after expansion and rewriting of the
        exponentials).
    """
    return simplify(expand(expression)) == 0


def _asymptotic_terms(system):
    """
    Terms x_{0,j}(t_0, ..., t_Ne) of the asymptotic series, as they appear in the equations at each order.

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).

    Returns
    -------
    terms : list of sympy.Function
        x_{0,0}, ..., x_{0,Ne}, functions of the time scales.
    """
    tS = system.mms.tS
    return [Function(rf"x_{{0,{order}}}", real=True)(*tS) for order in range(system.mms.Ne + 1)]


def _forcing(system):
    r"""
    Forcing term F / 2 (exp(j(omega0 t0 + sigma t1)) + cc), written with the time scales.

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).

    Returns
    -------
    forcing : sympy.Expr
        The forcing term, with the scaled amplitude F.
    """
    t0, t1 = system.mms.tS[0], system.mms.tS[1]
    phase  = system.omega0*t0 + system.sigma*t1
    return system.F/2*(exp(I*phase) + exp(-I*phase))


def _residual(system, order):
    r"""
    Equation at a given order with the solutions substituted.

    The x_{0,j} are replaced by the solutions ``mms.sol.xO``, then the derivatives of the complex amplitude A
    with respect to the slow times by the secular conditions ``mms.sol.DA`` (second derivatives included).

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).
    order : int
        Order of the equation.

    Returns
    -------
    residual : sympy.Expr
        The equation with the solutions substituted; 0 if the solutions are right.
    """
    mms = system.mms
    tS  = mms.tS
    A   = mms.coord.A[0]

    # Solutions of each order
    solutions = dict(zip(_asymptotic_terms(system), mms.sol.xO[0]))
    residual  = mms.EqO[0][order].subs(solutions).doit()

    # Derivatives of A from the secular conditions (second derivatives first)
    derivatives = []
    for slow in range(1, mms.Ne + 1):
        derivatives.append((Derivative(A, (tS[slow], 2)), mms.sol.DA[0][slow].diff(tS[slow])))
    for slow in range(1, mms.Ne + 1):
        derivatives.append((Derivative(A, tS[slow]), mms.sol.DA[0][slow]))
    residual = sub_deep(residual, derivatives)
    return residual


#%% Equations at each order: structure
@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_one_equation_per_order(duffing, Ne):
    """
    One equation for each order 0, ..., Ne.
    """
    system = duffing(FORM, Ne)
    assert len(system.mms.EqO) == 1
    assert len(system.mms.EqO[0]) == Ne + 1


@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_no_epsilon_left_in_the_equations_at_each_order(duffing, Ne):
    """
    Once the equations are ordered, eps does not appear in any of them.
    """
    system = duffing(FORM, Ne)
    for order, equation in enumerate(system.mms.EqO[0]):
        assert system.eps not in equation.free_symbols, f"eps left in the equation at order {order}."


@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_equations_at_each_order_add_up_to_the_expanded_equation(duffing, Ne):
    r"""
    sum_j eps^j EqO_j gives back the equation with the series, the time scales and the scaling introduced,
    truncated at order Ne (rebuilt here from the substitutions of the MMS).
    """
    system = duffing(FORM, Ne)
    mms    = system.mms
    sub    = mms.sub

    # Equation with the series, the time scales and the scaling, truncated at order Ne
    expanded = ((system.dyn.Eq[0].subs(sub.sub_omegas).subs(sub.sub_scaling)
                 .subs(sub.sub_x).doit().subs(sub.sub_xO_t).doit().expand().subs(sub.sub_t).doit())
                .series(system.eps, n=Ne + 1).removeO() - mms.forcing.forcing_term[0])

    weighted_sum = sum(system.eps**order*equation for order, equation in enumerate(mms.EqO[0]))
    assert _is_zero(weighted_sum - expanded)


#%% Equations at each order: form
def test_equations_first_order(duffing):
    """
    Equations at orders 0 and 1 for Ne = 1, against the hand derivation (Nayfeh).
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t0, t1 = system.mms.tS
    x0, x1 = _asymptotic_terms(system)
    omega0, gamma, c = system.omega0, system.gamma, system.c

    order_0 = x0.diff(t0, 2) + omega0**2*x0
    order_1 = (x1.diff(t0, 2) + omega0**2*x1 + 2*x0.diff(t0, t1) + c*x0.diff(t0) + gamma*x0**3
               - _forcing(system))
    assert _is_zero(system.mms.EqO[0][0] - order_0)
    assert _is_zero(system.mms.EqO[0][1] - order_1)


def test_equations_second_order(duffing):
    """
    Equations at orders 1 and 2 for Ne = 2, against the hand derivation (Nayfeh).
    """
    system = duffing(FORM, NE_SECOND_ORDER)
    t0, t1, t2 = system.mms.tS
    x0, x1, x2 = _asymptotic_terms(system)
    omega0, gamma, c = system.omega0, system.gamma, system.c

    order_1 = x1.diff(t0, 2) + omega0**2*x1 + 2*x0.diff(t0, t1) + gamma*x0**3
    order_2 = (x2.diff(t0, 2) + omega0**2*x2 + 2*x1.diff(t0, t1) + x0.diff(t1, 2) + 2*x0.diff(t0, t2)
               + c*x0.diff(t0) + 3*gamma*x0**2*x1 - _forcing(system))
    assert _is_zero(system.mms.EqO[0][1] - order_1)
    assert _is_zero(system.mms.EqO[0][2] - order_2)


#%% Solutions
def test_leading_order_solution(duffing):
    """
    x_0 = A exp(j omega0 t0) + cc (Nayfeh).
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t0 = system.mms.tS[0]
    A  = system.mms.coord.A[0]
    reference = A*exp(I*system.omega0*t0) + conjugate(A)*exp(-I*system.omega0*t0)
    assert _is_zero(system.mms.sol.xO[0][0] - reference)


def test_secular_condition_first_order(duffing):
    """
    Secular condition at order 1: 2j omega0 (D1 A + c A / 2) + 3 gamma A^2 conj(A) - F exp(j sigma t1) / 2 (Nayfeh).
    The amplitude equation DA is the D1 A cancelling it.
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t1 = system.mms.tS[1]
    A  = system.mms.coord.A[0]
    omega0, gamma, c, F = system.omega0, system.gamma, system.c, system.F

    secular = (2*I*omega0*(A.diff(t1) + c*A/2) + 3*gamma*A**2*conjugate(A)
               - F/2*exp(I*system.sigma*t1))
    assert _is_zero(system.mms.sol.sec[0][1] - secular)
    assert _is_zero(secular.subs(A.diff(t1), system.mms.sol.DA[0][1]))


def test_first_order_solution(duffing):
    """
    x_1 = gamma A^3 exp(3j omega0 t0) / (8 omega0^2) + cc: the third harmonic only (Nayfeh).
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t0 = system.mms.tS[0]
    A  = system.mms.coord.A[0]
    omega0, gamma = system.omega0, system.gamma
    reference = gamma/(8*omega0**2)*(A**3*exp(3*I*omega0*t0) + conjugate(A)**3*exp(-3*I*omega0*t0))
    assert _is_zero(system.mms.sol.xO[0][1] - reference)


@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_solutions_solve_the_equations_at_each_order(duffing, Ne):
    """
    With the solutions and the secular conditions substituted, the equation at each order reduces to 0.
    """
    system = duffing(FORM, Ne)
    for order in range(Ne + 1):
        assert _is_zero(_residual(system, order)), f"The solutions do not solve the equation at order {order}."
