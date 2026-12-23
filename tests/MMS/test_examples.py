# -*- coding: utf-8 -*-
r"""
Regression tests: the systems of the examples, compared with reference results.

Each builder below repeats the symbolic part of one script of ``examples/`` (same equations, parameters, scaling
and calls), and the numerical curves it plots (same numerical values). The results are collected in a dictionary
(name -> sympy expression, list, matrix or numpy array) and compared with the reference results stored in
``tests/MMS/references/<example>.json``, which were computed with oscilate 1.0.7, whose examples were checked by
the author.

Expressions are compared numerically: they must contain parameters of the same names, and give the same value
at two points where each parameter takes a value drawn from its name. This accepts an expression written in
another form, but not another result.

* ``python -m pytest --update-references`` rewrites the references from the current code (to do only when a
  change of result is wanted, then check the differences with git);
* ``python -m pytest --runslow`` also runs the slow systems (several minutes each), and the example scripts
  themselves.
"""

#%% Imports
import json
import pathlib
import random
import runpy
import sys

import matplotlib.pyplot as plt
import numpy as np
import pytest
from sympy import (Basic, Float, Function, MatrixBase, Rational, cos, sin, solve, sqrt, srepr, sympify,
                   symbols)
from sympy.core.function import AppliedUndef

from oscilate import MMS

#%% Parameters
REFERENCES = pathlib.Path(__file__).parent / "references"           # Folder of the reference results
EXAMPLES   = pathlib.Path(__file__).parents[2] / "examples"           # Folder of the example scripts
N_POINTS   = 25        # Number of points kept from each numerical curve
RTOL       = 1e-8      # Relative tolerance of the comparisons
DIGITS     = 30        # Precision of the numerical evaluation of the expressions


#%% Collection of the results
def _collect(results, prefix, obj, names):
    """
    Add to `results` the attributes of `obj` that exist, under the keys ``prefix + "." + name``.
    """
    for name in names:
        if hasattr(obj, name):
            results[f"{prefix}.{name}"] = getattr(obj, name)


def _collect_ss(ss, prefix="ss"):
    r"""
    Results of a steady state: modulation equations, solution, forced response, backbone curve, limit cycle and
    stability analysis (those that were computed).

    Parameters
    ----------
    ss : Steady_state
        The steady state.
    prefix : str, optional
        Prefix of the keys.
        Default is ``"ss"``.

    Returns
    -------
    results : dict
        Name -> result.
    """
    results = {}
    _collect(results, f"{prefix}.sol", ss.sol, ["fa", "fbeta", "x", "fp", "fq"])
    _collect(results, f"{prefix}.sol_forced", ss.sol_forced, ["fa", "fbeta", "sigma", "a2", "F"])
    _collect(results, f"{prefix}.sol_bbc", ss.sol_bbc, ["sigma", "omega", "x", "xmax"])
    _collect(results, f"{prefix}.sol_LC", ss.sol_LC, ["a", "sigma", "omega", "x", "xmax"])
    if hasattr(ss.sol_forced, "stab"):
        _collect(results, f"{prefix}.sol_forced.stab", ss.sol_forced.stab,
                 ["Jsol", "tr_Jsol", "det_Jsol", "Jsolc", "tr_Jsolc", "det_Jsolc", "eigvals", "bif_a",
                  "bif_sigma", "tr_a", "tr_sigma", "blocks", "blocks_tr", "blocks_det", "blocks_eigvals",
                  "blocks_bif_a", "blocks_bif_sig", "blocks_tr_a", "blocks_tr_sig"])
    return results


def _curve(array):
    """
    `N_POINTS` points of a numerical curve, regularly spaced (to keep the reference files small).
    """
    array = np.asarray(array)
    if array.ndim == 0 or array.size <= N_POINTS:
        return array
    return array[np.linspace(0, array.size - 1, N_POINTS).astype(int)]


def _collect_curves(results, prefix, obj, names):
    """
    Add to `results` the numerical curves of a visualisation object (each array, or list of arrays, reduced to
    `N_POINTS` points).
    """
    for name in names:
        if hasattr(obj, name):
            value = getattr(obj, name)
            if isinstance(value, (list, tuple)):
                results[f"{prefix}.{name}"] = [_curve(item) for item in value]
            else:
                results[f"{prefix}.{name}"] = _curve(value)


def _collect_frc(results, BBC, FRC):
    """ Numerical curves of a backbone curve and a frequency response curve. """
    _collect_curves(results, "BBC", BBC, ["omega", "xmax"])
    _collect_curves(results, "FRC", FRC, ["omega", "phase", "omega_bif"])


#%% Builders of the systems of the examples
def _scaled_mms(dyn, eps, Ne, omega_ref, param_to_scale, scaling, mms_class=None, orders_polar=None,
                **kwargs_mms):
    """
    Scale the parameters and apply the MMS, as in the examples.

    Returns
    -------
    param_scaled : list
        Scaled parameters.
    mms : Multiple_scales_system
        The MMS, applied.
    """
    param_scaled, sub_scaling = MMS.scale_parameters(param_to_scale, scaling, eps)
    mms_class = mms_class or MMS.Multiple_scales_oscillator
    mms = mms_class(dyn, eps, Ne, omega_ref, sub_scaling, **kwargs_mms)
    if orders_polar is None:
        mms.apply_MMS()
    else:
        mms.apply_MMS(orders_polar=orders_polar)
    return param_scaled, mms


def _duffing_parameters():
    r""" Symbols of the forced Duffing oscillator: :math:`\omega_0, F, c, \gamma, t, x, \epsilon`. """
    omega0, F, c = symbols(r'\omega_0, F, c', real=True, positive=True)
    gamma        = symbols(r'\gamma', real=True)
    t            = symbols('t')
    x            = Function(r'x', real=True)(t)
    eps          = symbols(r"\epsilon", real=True, positive=True)
    return omega0, F, c, gamma, t, x, eps


def _build_duffing_family(Ne, ratio_omegaMMS, scaling, fF=1, orders_polar="all", stability=True,
                          bif=True, F_value=1e-2, omega_ARC=None, a_max=1.2):
    r"""
    Forced Duffing oscillator :math:`\ddot{x} + \omega_0^2 x + \gamma x^3 + c \dot{x} = f_F F \cos(\omega t)`
    (examples ``Duffing_direct``, ``Duffing_parametric``, ``Duffing_subharmonic``, ``Duffing_superharmonic``).

    Parameters
    ----------
    Ne : int
        Truncation order.
    ratio_omegaMMS : int or Rational
        Ratio of the forcing frequency to :math:`\omega_0`.
    scaling : tuple
        Orders of :math:`\gamma, F, c`.
    fF : Expr, optional
        Forcing coefficient (:math:`-2x` for a parametric forcing).
    orders_polar : str, int or None, optional
        Argument of ``apply_MMS`` (None: default value).
    stability : bool, optional
        Run the stability analysis in polar coordinates.
    bif : bool, optional
        Compute the bifurcation curves of the frequency response.
    F_value : float, optional
        Numerical value of the forcing amplitude.
    omega_ARC : float or None, optional
        Forcing frequency of the amplitude response curve (None: no amplitude response curve).
    a_max : float, optional
        Largest amplitude of the curves.

    Returns
    -------
    results : dict
        Name -> result.
    """
    omega0, F, c, gamma, t, x, eps = _duffing_parameters()
    Eq  = x.diff(t, 2) + omega0**2*x + gamma*x**3 + c*x.diff(t)
    fF  = fF if not callable(fF) else fF(x)
    dyn = MMS.Dynamical_system(t, x, Eq, omega0, fF=fF, F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, Ne, omega0, (gamma, F, c), scaling, orders_polar=orders_polar,
                                    ratio_omegaMMS=ratio_omegaMMS)
    ss = MMS.Steady_state(mms)
    ss.solve_bbc(solve_dof=0, c=param_scaled[-1])
    ss.solve_forced(solve_dof=0)
    if stability:
        ss.stability_analysis_forced(coord="polar", eigenvalues=True, bifurcation_curves=True)
    results = _collect_ss(ss)

    # Numerical curves
    param = [(omega0, 1), (c, 1e-2), (gamma, 0.2), (ss.coord.a[0], np.linspace(1e-10, a_max, 1000))]
    param_FRC = param + [(dyn.forcing.F, F_value)]
    BBC = MMS.visualisation.Backbone_curve(mms, ss, dyn, param_FRC)
    FRC = MMS.visualisation.Frequency_response_curve(mms, ss, dyn, param_FRC, bif=bif)
    _collect_frc(results, BBC, FRC)
    if omega_ARC is not None:
        ARC = MMS.visualisation.Amplitude_response_curve(mms, ss, dyn, param + [(mms.omega, omega_ARC)])
        _collect_curves(results, "ARC", ARC, ["F", "phase"])
    return results


def build_duffing_direct():
    """ ``examples/Duffing_direct.py``: primary resonance, third order. """
    return _build_duffing_family(Ne=3, ratio_omegaMMS=1, scaling=(1, 3, 3), orders_polar=None, omega_ARC=1.05)


def build_duffing_parametric():
    """ ``examples/Duffing_parametric.py``: parametric resonance (forcing -2xF cos(omega t), omega ~ 2 omega0). """
    return _build_duffing_family(Ne=1, ratio_omegaMMS=2, scaling=(1, 1, 1), fF=lambda x: -2*x, F_value=2e-2,
                                 omega_ARC=2.05)


def build_duffing_subharmonic():
    """ ``examples/Duffing_subharmonic.py``: subharmonic resonance of order 3 (omega ~ 3 omega0), hard forcing. """
    return _build_duffing_family(Ne=1, ratio_omegaMMS=3, scaling=(1, 0, 1), stability=False, bif=False,
                                 F_value=2, omega_ARC=3.15)


def build_duffing_superharmonic():
    """ ``examples/Duffing_superharmonic.py``: superharmonic resonance of order 3 (omega ~ omega0/3), hard forcing. """
    return _build_duffing_family(Ne=1, ratio_omegaMMS=Rational(1, 3), scaling=(1, 0, 1), stability=False,
                                 bif=False, F_value=0.5)


def build_duffing_direct_complex():
    """ ``examples/Duffing_direct_complex.py``: backbone curves at order 5, complex and oscillator forms. """
    omega0, F, c, gamma, t, x, eps = _duffing_parameters()
    Eq  = x.diff(t, 2) + omega0**2*x + gamma*x**3 + c*x.diff(t)
    dyn = MMS.Dynamical_system(t, x, Eq, omega0, F=F)
    dyn.complex_form()
    results = {}
    for name, mms_class, Ne in [("complex", MMS.Multiple_scales_complex, 5),
                                ("oscillator", MMS.Multiple_scales_oscillator, 5),
                                ("oscillator_Ne1", MMS.Multiple_scales_oscillator, 1)]:
        param_scaled, mms = _scaled_mms(dyn, eps, Ne, omega0, (gamma, F, c), (1, 5, 5), mms_class=mms_class,
                                        orders_polar="all")
        ss = MMS.Steady_state(mms)
        ss.solve_bbc(solve_dof=0, c=param_scaled[-1])
        results.update(_collect_ss(ss, prefix=f"ss_{name}"))
        param = [(omega0, 1), (gamma, 0.5), (ss.coord.a[0], np.linspace(1e-10, 1.6, 1000)),
                 (dyn.forcing.F, 1e-2)]
        BBC = MMS.visualisation.Backbone_curve(mms, ss, dyn, param)
        _collect_curves(results, f"BBC_{name}", BBC, ["omega", "xmax"])
    return results


def build_oscillator_odd_nl():
    """ ``examples/Oscillator_odd_NL.py``: cubic, quintic and septic nonlinearities, third order. """
    omega0, F, c, gamma, t, x, eps = _duffing_parameters()
    gamma3, gamma5, gamma7 = symbols(r'\gamma_3, \gamma_5, \gamma_7', real=True)
    Eq  = x.diff(t, 2) + omega0**2*x + gamma3*x**3 + gamma5*x**5 + gamma7*x**7 + c*x.diff(t)
    dyn = MMS.Dynamical_system(t, x, Eq, omega0, F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, 3, omega0, (gamma3, gamma5, gamma7, F, c), (1, 1, 1, 3, 3),
                                    orders_polar=0)
    ss = MMS.Steady_state(mms)
    ss.solve_forced(solve_dof=0)
    ss.solve_bbc(solve_dof=0, c=param_scaled[-1])
    ss.stability_analysis_forced(coord="polar", eigenvalues=True, bifurcation_curves=True)
    results = _collect_ss(ss)
    param = [(omega0, 1), (c, 1e-2), (gamma3, 0.2), (gamma5, -0.3), (gamma7, 0.12),
             (ss.coord.a[0], np.linspace(1e-10, 2, 1000))]
    param_FRC = param + [(dyn.forcing.F, 1.4e-2)]
    BBC = MMS.visualisation.Backbone_curve(mms, ss, dyn, param_FRC)
    FRC = MMS.visualisation.Frequency_response_curve(mms, ss, dyn, param_FRC)
    _collect_frc(results, BBC, FRC)
    ARC = MMS.visualisation.Amplitude_response_curve(mms, ss, dyn, param + [(mms.omega, 1.02)])
    _collect_curves(results, "ARC", ARC, ["F", "phase"])
    return results


def build_rayleigh_parametric():
    """ ``examples/Rayleigh_parametric.py``: Rayleigh oscillator with parametric forcing. """
    omega0, F, c, gamma, t, x, eps = _duffing_parameters()
    Eq  = x.diff(t, 2) + omega0**2*x + gamma*x.diff(t)**3 - c*x.diff(t)
    dyn = MMS.Dynamical_system(t, x, Eq, omega0, fF=-2*x, F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, 1, omega0, (gamma, F, c), (1, 1, 1), orders_polar="all",
                                    ratio_omegaMMS=2)
    ss = MMS.Steady_state(mms)
    ss.solve_bbc(solve_dof=0, c=param_scaled[-1])
    ss.solve_forced(solve_dof=0)
    ss.stability_analysis_forced(coord="polar", eigenvalues=True)
    results = _collect_ss(ss)
    param = [(omega0, 1), (c, 1e-1), (gamma, 1e-1), (ss.coord.a[0], np.linspace(1e-10, 2, 1000))]
    param_FRC = param + [(dyn.forcing.F, 1e-1)]
    BBC = MMS.visualisation.Backbone_curve(mms, ss, dyn, param_FRC)
    FRC = MMS.visualisation.Frequency_response_curve(mms, ss, dyn, param_FRC, bif=False)
    _collect_frc(results, BBC, FRC)
    ARC = MMS.visualisation.Amplitude_response_curve(mms, ss, dyn, param + [(mms.omega, 2.02)])
    _collect_curves(results, "ARC", ARC, ["F", "phase"])
    return results


def build_van_der_pol():
    """ ``examples/Van_der_Pol.py``: second order, detuned natural frequency, transient and limit cycle. """
    omega0, c = symbols(r'\omega_0, c', real=True, positive=True)
    mu        = symbols(r'\mu', real=True, positive=True)
    t         = symbols('t')
    x         = Function(r'x', real=True)(t)
    eps       = symbols(r"\epsilon", real=True, positive=True)
    sigma0    = symbols(r"\sigma_0", real=True)
    Eq  = x.diff(t, 2) + omega0**2*x + mu*(x**2 - 1)*x.diff(t)
    dyn = MMS.dyn_sys.Dynamical_system(t, x, Eq, omega0, F=0)
    param_scaled, mms = _scaled_mms(dyn, eps, 2, sympify(1), (mu, sigma0), (1, 1), orders_polar="all",
                                    ratio_omegaMMS=1, ratio_omega_osc=[1], detunings=[sigma0])
    mms.solve_transient(solve_dof=0)
    ss = MMS.Steady_state(mms)
    ss.solve_LC(solve_dof=0)
    J   = ss.Jacobian_polar()
    JSS = J.applyfunc(lambda expr: expr.subs(ss.sub.sub_solve_LC).subs(ss.sub.sub_scaling_back))
    results = _collect_ss(ss)
    _collect(results, "mms.sol_transient", mms.sol_transient, ["a", "beta", "psi", "omega", "x"])
    results["JSS"]     = JSS
    results["eigvals"] = list(JSS.eigenvals().keys())

    # Numerical curves: limit cycle and transient responses from inside and outside
    param = [(sigma0, 1 - 0.8), (mu, 0.3)]
    LC = MMS.visualisation.Limit_cycle(mms, ss, param)
    _collect_curves(results, "LC", LC, ["a", "x", "dxdt"])
    IC = [list(mms.sol_transient.IC["a"].values())[0], list(mms.sol_transient.IC["beta"].values())[0]]
    for name, a_init in [("TR_in", 0.5), ("TR_ex", 3.5)]:
        param_transient = param + [(mms.t, np.linspace(0, 60, 10000)), (IC[0], a_init), (IC[1], 0)]
        TR = MMS.visualisation.Transient_response(mms, param_transient)
        _collect_curves(results, name, TR, ["a", "psi", "x", "dxdt"])
    return results


def build_duffing_11_direct():
    """ ``examples/Duffing_11_direct.py``: two coupled Duffing oscillators in 1:1 internal resonance. """
    omega0, F, c0, c1       = symbols(r'\omega_0, F, c_0, c_1', real=True, positive=True)
    gamma0, gamma1, gamma01 = symbols(r'\gamma_0, \gamma_1, \gamma_{01}', real=True)
    t  = symbols('t')
    x0 = Function(r'x_0', real=True)(t)
    x1 = Function(r'x_1', real=True)(t)
    eps = symbols(r"\epsilon", real=True, positive=True)
    Eq0 = x0.diff(t, 2) + omega0**2*x0 + gamma0*x0**3 + gamma01*x0*x1**2 + c0*x0.diff(t)
    Eq1 = x1.diff(t, 2) + omega0**2*x1 + gamma1*x1**3 + gamma01*x0**2*x1 + c1*x1.diff(t)
    dyn = MMS.Dynamical_system(t, [x0, x1], [Eq0, Eq1], [omega0, omega0], fF=[0, 1], F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, 1, omega0, (gamma0, gamma1, gamma01, F, c0, c1), (1,)*6,
                                    ratio_omegaMMS=1)
    ss = MMS.Steady_state(mms)
    ss.solve_bbc(solve_dof=1, c=param_scaled[-2:])
    ss.solve_forced(solve_dof=1)
    ss.stability_analysis_forced(coord="cartesian", eigenvalues=False, rewrite_polar=True)
    results = _collect_ss(ss)

    # Coupled free solution, computed by hand in the example
    Dbeta         = symbols(r"\Delta\beta", real=True)
    sub_phase     = [(ss.coord.beta[1], ss.coord.beta[0] + Dbeta)]
    fa_free       = [fai.subs(ss.sub.sub_free + sub_phase) for fai in ss.sol.fa]
    chi           = symbols(r"\chi", real=True)
    fbeta_free    = [fbetai.subs(ss.sub.sub_free + sub_phase + [(cos(2*Dbeta), chi)]) for fbetai in ss.sol.fbeta]
    a02_sol       = solve(fbeta_free[0], ss.coord.a[0]**2)[1]
    results["Dbeta_sol"] = solve(fa_free[0], Dbeta)
    results["a02_sol"]   = a02_sol
    results["sig_bbc"]   = solve(fbeta_free[1].subs(ss.coord.a[0]**2, a02_sol), mms.sigma)[0].subs(chi**2, 1)
    return results


def build_duffing_13():
    """ ``examples/Duffing_13.py``: two coupled oscillators in 1:3 internal resonance, backbone curve. """
    omega0, omega1, F, mu0, ma0 = symbols(r'\omega_0, \omega_1, F, \mu_0, \mu_1', real=True, positive=True)
    alphas = [symbols(r'\alpha_{{{}}}'.format(ii), real=True) for ii in range(1, 9)]
    Gam0, Gam1 = symbols(r"\Gamma_0, \Gamma_1", real=True)
    t  = symbols('t')
    x0 = Function(r'x_0', real=True)(t)
    x1 = Function(r'x_1', real=True)(t)
    eps    = symbols(r"\epsilon", real=True, positive=True)
    sigma1 = symbols(r"\sigma_1", real=True)
    Eq0 = x0.diff(t, 2) + omega0**2*x0 + 2*mu0*x0.diff(t) + sum([alphas[ii]*x0**(3-ii)*x1**ii for ii in range(4)])
    Eq1 = x1.diff(t, 2) + omega1**2*x1 + 2*ma0*x1.diff(t) + sum([alphas[4+ii]*x0**(3-ii)*x1**ii for ii in range(4)])
    dyn = MMS.Dynamical_system(t, [x0, x1], [Eq0, Eq1], [omega0, omega1], fF=[Gam0, Gam1], F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, 1, omega0, (*alphas, F, mu0, ma0, sigma1), (1,)*12,
                                    ratio_omegaMMS=3, ratio_omega_osc=[1, 3], detunings=[0, sigma1])
    ss = MMS.Steady_state(mms)
    ss.solve_bbc(solve_dof=1, c=param_scaled[9:11])
    return _collect_ss(ss)


def build_quadratic_12():
    """ ``examples/quadratic_12.py``: two oscillators with quadratic coupling in 1:2 internal resonance. """
    omega0, omega1, F, mu0, ma0 = symbols(r'\omega_0, \omega_1, F, \mu_0, \mu_1', real=True, positive=True)
    alpha0, alpha1 = symbols(r"\alpha_0, \alpha_1", real=True)
    eta0, eta1     = symbols(r"\eta_0, \eta_1", real=True)
    t  = symbols('t')
    x0 = Function(r'x_0', real=True)(t)
    x1 = Function(r'x_1', real=True)(t)
    eps    = symbols(r"\epsilon", real=True, positive=True)
    sigma1 = symbols(r"\sigma_1", real=True)
    Eq0 = x0.diff(t, 2) + omega0**2*x0 + 2*mu0*x0.diff(t) + alpha0*x0*x1
    Eq1 = x1.diff(t, 2) + omega1**2*x1 + 2*ma0*x1.diff(t) + alpha1*x0**2
    dyn = MMS.Dynamical_system(t, [x0, x1], [Eq0, Eq1], [omega0, omega1], fF=[eta0, eta1], F=F)
    param_scaled, mms = _scaled_mms(dyn, eps, 1, omega0, (F, eta0, eta1, mu0, ma0, sigma1, alpha0, alpha1),
                                    (0, 1, 2, 1, 1, 1, 0, 0), orders_polar="all", ratio_omegaMMS=2,
                                    ratio_omega_osc=[1, 2], detunings=[0, sigma1], eps_pow_0=1)
    ss = MMS.Steady_state(mms)
    ss.solve_bbc(solve_dof=0, c=param_scaled[3:5])
    results = _collect_ss(ss)

    # Coupled forced solution, computed by hand in the example
    a, beta   = ss.coord.a, ss.coord.beta
    Dbeta     = symbols(r"\Delta\beta", real=True)
    sub_phase = [(beta[0], Rational(1, 2)*(beta[1] - Dbeta))]
    fa        = [fai.subs(sub_phase) for fai in ss.sol.fa]
    fbeta     = [fbetai.subs(sub_phase) for fbetai in ss.sol.fbeta]
    dic_fa0    = fa[0].collect(sin(Dbeta), evaluate=False)
    dic_fbeta0 = fbeta[0].collect(cos(Dbeta), evaluate=False)
    Eq_a1      = (dic_fa0[1]/dic_fa0[sin(Dbeta)])**2 + (dic_fbeta0[1]/dic_fbeta0[cos(Dbeta)])**2 - 1
    a1_2_sol   = solve(Eq_a1, a[1]**2)[0]
    Dbeta_sol  = solve(fa[0], Dbeta)
    chi        = symbols(r"\chi", real=True)
    sub_Dbeta  = [(sin(Dbeta), sin(Dbeta_sol[0])), (cos(Dbeta), chi*cos(Dbeta_sol[0]))]
    dic_fa1    = fa[1].collect(sin(beta[1]), evaluate=False)
    dic_fbeta1 = fbeta[1].collect(cos(beta[1]), evaluate=False)
    Eq_a0      = (((dic_fa1[1]/dic_fa1[sin(beta[1])])**2 + (dic_fbeta1[1]/dic_fbeta1[cos(beta[1])])**2 - 1)
                  .subs(sub_Dbeta).subs(a[1]**2, a1_2_sol)).simplify()
    results["a1_2_sol"]  = a1_2_sol
    results["Dbeta_sol"] = Dbeta_sol
    results["a0_2_sol"]  = solve(Eq_a0, a[0]**2)
    return results


def build_cpva_sh():
    """ ``examples/CPVA_SH.py``: centrifugal pendulum vibration absorbers, subharmonic resonance (2 modes). """
    nP, nt, mu, eta, Lm, b, T1 = symbols(r"n_p, n_t, \mu, \eta, \Lambda_m, b, T_1", real=True, positive=True)
    Lc, alpha1, alpha3, x4     = symbols(r"\Lambda_c, \alpha_1, \alpha_3, x_4", real=True)
    t   = symbols('t')
    z1  = Function(r'\zeta_1', real=True)(t)
    z2  = Function(r'\zeta_2', real=True)(t)
    eps = symbols(r"\epsilon", real=True, positive=True)
    dz1, dz2, ddz1, ddz2 = z1.diff(t), z2.diff(t), z1.diff(t, 2), z2.diff(t, 2)
    f1 = -Lm**-1 * ((Lm*dz1 - nt**2*(1+nt**2)*z1*z2) * (mu*nP**2*Lc*z2)
                    + 2*mu*nt**2*Lm*dz1*(z1*dz1 + z2*dz2)
                    + 6*eta*alpha1*alpha3*(z1*dz1**2 + 2*z2*dz1*dz2 + z1*dz2**2 + z1**2*ddz1
                                           + 2*z1*z2*ddz2 + z2**2*ddz1)
                    - 2*x4*(z1**3 + 3*z1*z2**2)
                    + b*dz1)
    f2 = -Lm**-1 * ((Lc + Lm*dz2 - Rational(1, 2)*nt**2*(1+nt**2)*(z1**2 + z2**2)) * (mu*nP**2*Lc*z2)
                    + 2*mu*nt**2*(Lc + Lm*dz2)*(z1*dz1 + z2*dz2)
                    - Lc*mu*nP**2*Rational(1, 2)*nt**2*(1+nt**2)*(3*z1**2*z2 + z2**3)
                    + Lc*mu*nt**2*(1+nt**2)*(2*z1*dz1*dz2 + z2*dz1**2 + z2*dz2**2)
                    + 6*eta*alpha1*alpha3*(2*z1*dz1*dz2 + z2*dz1**2 + z2*dz2**2
                                           + 2*z1*ddz1*z2 + ddz2*z1**2 + ddz2*z2**2)
                    - 2*x4*(3*z1**2*z2 + z2**3)
                    + b*dz2)
    fF1 = -Lm**-1 * (Lm*dz1 - nt**2*(1+nt**2)*z1*z2)
    fF2 = -Lm**-1 * (Lc + Lm*dz2 - Rational(1, 2)*nt**2*(1+nt**2)*(z1**2 + z2**2))
    Eq1 = ddz1 + nP**2*z1 - f1
    Eq2 = ddz2 + nP**2*z2 - f2
    dyn = MMS.Dynamical_system(t, [z1, z2], [Eq1, Eq2], [nP, nP], F=T1, fF=[fF1, fF2])
    param_scaled, mms = _scaled_mms(dyn, eps, 1, nP, (mu, alpha3, x4, b, T1), (1,)*5, ratio_omegaMMS=2)
    ss = MMS.Steady_state(mms)

    # Parameters of the example
    cc     = symbols(r"c_c", real=True, positive=True)
    ct, cp = symbols(r"c_t, c_p", real=True)
    mut, alpha3t, x4t = param_scaled[0:3]
    def_param = [(cp, 3*(x4t + 2*nP**2*eta*alpha1*alpha3t)),
                 (ct, Rational(1, 2) * Lc*mut*nP**2*nt**2*(1+nt**2)),
                 (cc, mut*nt**4)]
    sub_nt    = [(nt, nP*sqrt(Lm))]
    sub_param = [(x4t, solve(def_param[0][1] - def_param[0][0], x4t)[0]),
                 (Lc*mut*nt, solve(def_param[1][1] - def_param[1][0], Lc*mut*nt)[0]),
                 (mut*nt, solve(def_param[2][1] - def_param[2][0], mut*nt)[0])]
    a, beta   = ss.coord.a, ss.coord.beta
    collect_f = [a[0]*a[1]**2*sin(beta[0]-beta[1]), a[0]**2*a[1]*sin(beta[0]-beta[1]),
                 a[0]*a[1]**2*cos(beta[0]-beta[1]), a[0]**2*a[1]*cos(beta[0]-beta[1]),
                 a[0]**3, a[1]**3, a[0]*a[1]**2, a[0]**2*a[1]**2]
    ss.sol.fa    = [fa_ix.subs(sub_param+sub_nt).simplify().expand().collect(collect_f) for fa_ix in ss.sol.fa]
    ss.sol.fbeta = [fb_ix.subs(sub_param+sub_nt).simplify().expand().collect(collect_f) for fb_ix in ss.sol.fbeta]
    ss.solve_forced(solve_dof=0)
    ss.solve_bbc(solve_dof=0, c=param_scaled[-2])
    ss.stability_analysis_forced(coord="cartesian", rewrite_polar=False, eigenvalues=True, bifurcation_curves=True,
                                 analyse_blocks=True, kwargs_bif=dict(var_a=True, var_sig=True, solver=solve))
    return _collect_ss(ss)


#: Systems of the examples: name -> (builder, slow). The slow ones (several minutes) run with ``--runslow``.
SYSTEMS = {
    "Duffing_direct":         (build_duffing_direct,         False),
    "Duffing_parametric":     (build_duffing_parametric,     False),
    "Duffing_subharmonic":    (build_duffing_subharmonic,    False),
    "Duffing_superharmonic":  (build_duffing_superharmonic,  False),
    "Rayleigh_parametric":    (build_rayleigh_parametric,    False),
    "Van_der_Pol":            (build_van_der_pol,            False),
    "Duffing_11_direct":      (build_duffing_11_direct,      False),
    "Duffing_13":             (build_duffing_13,             False),
    "quadratic_12":           (build_quadratic_12,           False),
    "CPVA_SH":                (build_cpva_sh,                True),
    "Oscillator_odd_NL":      (build_oscillator_odd_nl,      True),
    "Duffing_direct_complex": (build_duffing_direct_complex, True),
}


#%% Storage of the results
def to_json(value):
    """
    Convert a result into a JSON-compatible object.

    Expressions are stored with :func:`sympy.srepr` (exact, with the assumptions of the symbols) and with
    :func:`str` (readable, to review the differences); matrices and numpy arrays are tagged.
    """
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, np.ndarray):
        value = np.real_if_close(value)
        if np.iscomplexobj(value):
            return {"array_real": value.real.tolist(), "array_imag": value.imag.tolist()}
        return {"array": value.astype(float).tolist()}
    if isinstance(value, MatrixBase):
        return {"matrix": [[to_json(item) for item in row] for row in value.tolist()]}
    if isinstance(value, (list, tuple)):
        return [to_json(item) for item in value]
    if isinstance(value, dict):
        return {"dict": [[to_json(key), to_json(item)] for key, item in value.items()]}
    value = sympify(value)
    return {"srepr": srepr(value), "str": str(value)}


def from_json(value):
    """
    Convert back an object written by :func:`to_json`.
    """
    if value is None or isinstance(value, (bool, str)):
        return value
    if isinstance(value, list):
        return [from_json(item) for item in value]
    if "srepr" in value:
        return sympify(value["srepr"])
    if "array" in value:
        return np.array(value["array"], dtype=float)
    if "array_real" in value:
        return np.array(value["array_real"]) + 1j*np.array(value["array_imag"])
    if "matrix" in value:
        return {"matrix": [[from_json(item) for item in row] for row in value["matrix"]]}
    if "dict" in value:
        return {"dict": [[from_json(key), from_json(item)] for key, item in value["dict"]]}
    raise ValueError(f"Unknown stored object: {value}")


#%% Comparison
def _values(names, point):
    """
    Numerical values given to the parameters, drawn from their names (the same in the reference and the result).
    """
    return {name: Float(random.Random(f"{name}-{point}").uniform(0.3, 1.7), DIGITS) for name in names}


def _names(expr):
    """
    Names of the free symbols and of the undefined functions of an expression.
    """
    names = {str(symbol) for symbol in expr.free_symbols}
    names |= {str(function.func) for function in expr.atoms(AppliedUndef)}
    return names


def _evaluate(expr, values):
    """
    Numerical value of an expression, its parameters taking the given values (functions included).
    """
    sub_functions = {function: values[str(function.func)] for function in expr.atoms(AppliedUndef)}
    expr = expr.xreplace(sub_functions)
    sub_symbols = {symbol: values[str(symbol)] for symbol in expr.free_symbols}
    return complex(expr.xreplace(sub_symbols).evalf(DIGITS))


def _close(value_ref, value_new):
    """ True if two numbers are equal within the tolerance (nan equals nan). """
    if np.isnan(value_ref) or np.isnan(value_new):
        return np.isnan(value_ref) and np.isnan(value_new)
    return abs(value_new - value_ref) <= RTOL * max(1, abs(value_ref))


def compare(ref, new, path="result"):
    """
    Compare a result with its reference.

    Parameters
    ----------
    ref : object
        The reference, as returned by :func:`from_json`.
    new : object
        The result, converted by :func:`to_json` then :func:`from_json` (so that both have the same types).
    path : str, optional
        Name of the result, for the messages.

    Returns
    -------
    differences : list of str
        A message for each difference (empty if the result equals the reference).
    """
    if ref is None or isinstance(ref, (bool, str)):
        return [] if ref == new else [f"{path}: {new!r} instead of {ref!r}"]
    if isinstance(ref, list):
        if not isinstance(new, list) or len(new) != len(ref):
            return [f"{path}: {_short(new)} instead of a list of {len(ref)} items"]
        return [diff for ii, (item_ref, item_new) in enumerate(zip(ref, new))
                for diff in compare(item_ref, item_new, f"{path}[{ii}]")]
    if isinstance(ref, dict):
        key = next(iter(ref))
        if not isinstance(new, dict) or key not in new:
            return [f"{path}: {_short(new)} instead of a {key}"]
        return compare(ref[key], new[key], path)
    if isinstance(ref, np.ndarray):
        if not isinstance(new, np.ndarray) or new.shape != ref.shape:
            return [f"{path}: {_short(new)} instead of an array of shape {ref.shape}"]
        if np.allclose(new, ref, rtol=1e-7, atol=1e-10, equal_nan=True):
            return []
        return [f"{path}: array differs (largest difference {np.nanmax(np.abs(new - ref)):.3g})"]
    if not isinstance(new, Basic):
        return [f"{path}: {_short(new)} instead of an expression"]
    names_ref, names_new = _names(ref), _names(new)
    if names_ref != names_new:
        return [f"{path}: parameters {sorted(names_new)} instead of {sorted(names_ref)}"]
    for point in range(2):
        values = _values(names_ref, point)
        value_ref, value_new = _evaluate(ref, values), _evaluate(new, values)
        if not _close(value_ref, value_new):
            return [f"{path}: {_short(new)} instead of {_short(ref)} ({value_new:.10g} instead of {value_ref:.10g})"]
    return []


def _short(value, length=200):
    """ Text of a value, shortened for the messages. """
    text = str(value)
    return text if len(text) <= length else text[:length] + "..."


#%% Tests
def _params():
    """ One test per system; the slow ones are marked. """
    return [pytest.param(name, marks=[pytest.mark.slow] if slow else [], id=name)
            for name, (_, slow) in SYSTEMS.items()]


@pytest.mark.parametrize("name", _params())
def test_example_results(name, request):
    """
    The results of the system of an example equal the reference results.
    """
    file    = REFERENCES / f"{name}.json"
    results = {key: to_json(value) for key, value in SYSTEMS[name][0]().items()}
    if request.config.getoption("--update-references"):
        REFERENCES.mkdir(exist_ok=True)
        file.write_text(json.dumps(results, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        pytest.skip(f"reference results written in {file.name}")
    assert file.exists(), f"no reference results: run python -m pytest --update-references -k {name}"
    references = json.loads(file.read_text(encoding="utf-8"))
    differences  = [f"{key}: missing" for key in references if key not in results]
    differences += [f"{key}: new result" for key in results if key not in references]
    for key in references.keys() & results.keys():
        differences += compare(from_json(references[key]), from_json(results[key]), key)
    assert not differences, "\n".join(differences)


@pytest.mark.slow
@pytest.mark.parametrize("script", sorted(path.name for path in EXAMPLES.glob("*.py")))
def test_example_runs(script, monkeypatch):
    """
    The example script runs without error (its figures are not displayed).
    """
    monkeypatch.setattr(sys, "argv", [script])
    try:
        runpy.run_path(str(EXAMPLES / script), run_name="__main__")
    finally:
        plt.close("all")
