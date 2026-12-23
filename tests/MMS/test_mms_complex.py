# -*- coding: utf-8 -*-
r"""
Tests of the MMS applied to the complex form (:mod:`oscilate.MMS.mms_complex`), on the Duffing oscillator.

The complex form solves first-order equations on :math:`z = z_0 + \epsilon z_1 + \cdots`, with
:math:`x = z + \bar{z}` (see :mod:`test_dyn_sys`). The steps of :meth:`apply_MMS` are checked one by one:

* **Equations at each order** ``mms.EqO`` (internal consistency): one equation per order, no
  :math:`\epsilon` left once the equations are ordered;
* **Leading order** (independent reference, derived by hand): :math:`D_0 z_0 - \textrm{j} \omega_0 z_0 = 0`,
  solved by :math:`z_0 = A e^{\textrm{j}\omega_0 t_0}`;
* **Secular condition at order 1** (independent reference): the same amplitude equation as with the
  oscillator form (Nayfeh and Mook, *Nonlinear Oscillations*, 1979, Section 4.1),
  :math:`D_1 A = -c A / 2 + 3 \textrm{j} \gamma A^2 \bar{A} / (2 \omega_0) - \textrm{j} F e^{\textrm{j}\sigma t_1}
  / (4 \omega_0)`;
* **The solutions solve the equations** (internal consistency): replacing the :math:`z_j` by the solutions
  and the :math:`D_j A` by the secular conditions, each equation reduces to 0;
* **Physical solution** (internal consistency): ``mms.sol.xO`` is :math:`z_j + \bar{z}_j`.
"""

#%% Imports
import pytest
from sympy import Derivative, Function, I, conjugate, exp, expand, simplify

from oscilate.sympy_functions import sub_deep

#%% Parameters of the tests
FORM           = "complex"   # form of the MMS tested in this file
NE_ORDERS      = (1, 2)      # truncation orders tested
NE_FIRST_ORDER = 1           # truncation order of the first-order tests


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
        True if :func:`sympy.simplify` reduces `expression` to 0 (after expansion).
    """
    return simplify(expand(expression)) == 0


def _asymptotic_terms(system):
    """
    Terms z_{0,j}(t_0, ..., t_Ne) of the asymptotic series, as they appear in the equations at each order.

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).

    Returns
    -------
    terms : list of sympy.Function
        z_{0,0}, ..., z_{0,Ne}, functions of the time scales.
    """
    tS = system.mms.tS
    return [Function(rf"z_{{0,{order}}}", complex=True)(*tS) for order in range(system.mms.Ne + 1)]


def _residual(system, order):
    r"""
    Equation at a given order with the solutions substituted.

    The z_{0,j} (and their conjugates) are replaced by the solutions ``mms.sol.zO``, then the derivatives of
    the complex amplitude A with respect to the slow times by the secular conditions ``mms.sol.DA``.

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
    solutions = dict(zip(_asymptotic_terms(system), mms.sol.zO[0]))
    residual  = mms.EqO[0][order].subs(solutions).doit()

    # Derivatives of A from the secular conditions
    derivatives = [(Derivative(A, tS[slow]), mms.sol.DA[0][slow]) for slow in range(1, mms.Ne + 1)]
    residual = sub_deep(residual, derivatives)
    return residual


#%% Equations at each order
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


def test_leading_order_equation_and_solution(duffing):
    """
    D0 z0 - j omega0 z0 = 0, solved by z0 = A exp(j omega0 t0).
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t0 = system.mms.tS[0]
    z0 = _asymptotic_terms(system)[0]
    A  = system.mms.coord.A[0]
    assert _is_zero(system.mms.EqO[0][0] - (z0.diff(t0) - I*system.omega0*z0))
    assert _is_zero(system.mms.sol.zO[0][0] - A*exp(I*system.omega0*t0))


#%% Secular conditions and solutions
def test_amplitude_equation_first_order(duffing):
    """
    D1 A from the secular condition at order 1: same as with the oscillator form (Nayfeh).
    """
    system = duffing(FORM, NE_FIRST_ORDER)
    t1 = system.mms.tS[1]
    A  = system.mms.coord.A[0]
    omega0, gamma, c, F = system.omega0, system.gamma, system.c, system.F
    reference = (-c*A/2 + 3*I*gamma/(2*omega0)*A**2*conjugate(A)
                 - I*F/(4*omega0)*exp(I*system.sigma*t1))
    assert _is_zero(system.mms.sol.DA[0][1] - reference)


@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_solutions_solve_the_equations_at_each_order(duffing, Ne):
    """
    With the solutions and the secular conditions substituted, the equation at each order reduces to 0.
    """
    system = duffing(FORM, Ne)
    for order in range(Ne + 1):
        assert _is_zero(_residual(system, order)), f"The solutions do not solve the equation at order {order}."


@pytest.mark.parametrize("Ne", NE_ORDERS)
def test_physical_solution_is_z_plus_its_conjugate(duffing, Ne):
    """
    The solution on x at each order is z_j + conj(z_j).
    """
    system = duffing(FORM, Ne)
    for x_order, z_order in zip(system.mms.sol.xO[0], system.mms.sol.zO[0]):
        assert _is_zero(x_order - (z_order + conjugate(z_order)))
