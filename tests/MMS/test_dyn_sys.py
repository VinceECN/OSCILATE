# -*- coding: utf-8 -*-
r"""
Tests of the dynamical system (:mod:`oscilate.MMS.dyn_sys`).

* Storage of the inputs (internal consistency): a single oscillator is stored as lists of one element, the
  default forcing coefficient is 1, integers are converted to sympy numbers.
* Complex form (independent reference): with :math:`x = z + \bar{z}` and :math:`\dot{x} = \textrm{j}\omega_0
  (z - \bar{z})`, the Duffing oscillator
  :math:`\ddot{x} + \omega_0^2 x + \gamma x^3 + c \dot{x} = 0` becomes, multiplied by
  :math:`-\textrm{j} / (2 \omega_0)`,

  .. math::
      \dot{z} - \textrm{j} \omega_0 z + \frac{c}{2} (z - \bar{z}) - \frac{\textrm{j} \gamma}{2 \omega_0}
      (z + \bar{z})^3 = 0,

  derived by hand.
"""

#%% Imports
from sympy import Function, I, Integer, conjugate, simplify, symbols

from oscilate import MMS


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


#%% Storage of the inputs
def test_single_oscillator_stored_as_lists(duffing_symbols):
    """
    One oscillator: x, Eq and omegas are stored as lists of one element, the forcing coefficient defaults to 1,
    and the form is the oscillator form.
    """
    s   = duffing_symbols
    Eq  = s.x.diff(s.t, 2) + s.omega0**2*s.x
    dyn = MMS.Dynamical_system(s.t, s.x, Eq, s.omega0, F=s.F)
    assert dyn.ndof == 1
    assert dyn.x == [s.x]
    assert dyn.Eq == [Eq]
    assert dyn.omegas == [s.omega0]
    assert dyn.forcing.F == s.F
    assert dyn.forcing.fF == [1]
    assert dyn.form == "oscillator"


def test_two_oscillators_and_forcing_coefficients(duffing_symbols):
    """
    Two oscillators: the lists are kept; integer forcing coefficients become sympy numbers, an expression
    (parametric forcing) is kept.
    """
    s      = duffing_symbols
    x1     = Function("x_1", real=True)(s.t)
    omega1 = symbols(r"\omega_1", positive=True)
    Eqs    = [s.x.diff(s.t, 2) + s.omega0**2*s.x, x1.diff(s.t, 2) + omega1**2*x1]
    dyn    = MMS.Dynamical_system(s.t, [s.x, x1], Eqs, [s.omega0, omega1], F=s.F, fF=[2, x1])
    assert dyn.ndof == 2
    assert dyn.omegas == [s.omega0, omega1]
    assert dyn.forcing.fF == [2, x1]
    assert isinstance(dyn.forcing.fF[0], Integer)


def test_unforced_system(duffing_symbols):
    """
    Without forcing, F is the sympy zero.
    """
    s   = duffing_symbols
    dyn = MMS.Dynamical_system(s.t, s.x, s.x.diff(s.t, 2) + s.omega0**2*s.x, s.omega0)
    assert dyn.forcing.F == 0


#%% Complex form
def test_complex_form_of_the_duffing_oscillator(duffing_symbols):
    """
    Complex form of the Duffing oscillator, against the hand derivation; forcing coefficient -j/(2 omega0).
    """
    s   = duffing_symbols
    Eq  = s.x.diff(s.t, 2) + s.omega0**2*s.x + s.gamma*s.x**3 + s.c*s.x.diff(s.t)
    dyn = MMS.Dynamical_system(s.t, s.x, Eq, s.omega0, F=s.F)
    dyn.complex_form()

    z = dyn.z[0]
    reference = (z.diff(s.t) - I*s.omega0*z + s.c/2*(z - conjugate(z))
                 - I*s.gamma/(2*s.omega0)*(z + conjugate(z))**3)
    assert _is_zero(dyn.Eqz[0] - reference)
    assert _is_zero(dyn.forcing.fFz[0] + I/(2*s.omega0))
    assert dyn.form == ["oscillator", "complex"]


def test_complex_coordinates_reproduce_x_and_its_derivative(duffing_symbols):
    r"""
    The substitutions x -> z + conj(z), x' -> j omega0 (z - conj(z)) are consistent with z' = j omega0 z (free
    linear oscillator): differentiating x = z + conj(z) gives the substitution of x'.
    """
    s   = duffing_symbols
    dyn = MMS.Dynamical_system(s.t, s.x, s.x.diff(s.t, 2) + s.omega0**2*s.x, s.omega0)
    dyn.complex_form()

    z = dyn.z[0]
    substitutions = dict(dyn.sub_z)
    free_motion   = [(z.diff(s.t), I*s.omega0*z), (conjugate(z).diff(s.t), -I*s.omega0*conjugate(z))]
    dxdt = substitutions[s.x].diff(s.t).subs(free_motion)
    assert _is_zero(dxdt - substitutions[s.x.diff(s.t)])
