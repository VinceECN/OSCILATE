# -*- coding: utf-8 -*-
r"""
Tests of the numerical evaluation and plots of the results (:mod:`oscilate.MMS.visualisation`).

The classes convert the symbolic results into numpy arrays for given numerical values of the unscaled
parameters (:math:`\epsilon` disappears through the rescaling). Their arrays are compared to the closed-form
first-order results of Nayfeh and Mook, *Nonlinear Oscillations* (1979), evaluated here with numpy
(independent references):

* Duffing oscillator (Section 4.1), with :math:`\sigma = \omega - \omega_0`: backbone curve
  :math:`\omega = \omega_0 + 3 \gamma a^2 / (8 \omega_0)`, forced response
  :math:`\omega = \omega_0 + 3 \gamma a^2 / (8 \omega_0) \pm \sqrt{F^2 / (4 \omega_0^2 a^2) - c^2/4}`,
  bifurcation curves :math:`\omega = \omega_0 + 3 \gamma a^2 / (4 \omega_0) \pm \sqrt{9 \gamma^2 a^4 / (64
  \omega_0^2) - c^2/4}`, amplitude response :math:`F^2 = \omega_0^2 c^2 a^2 + a^2 (3 \gamma a^2 - 8 \omega_0
  \sigma)^2 / 16`;
* Van der Pol oscillator (Section 3.3.4): limit cycle of amplitude 2, transient amplitude
  :math:`a(t) = 2 / \sqrt{1 + (4 / a_i^2 - 1) e^{-\mu t}}`.

The plotting methods are only checked to return a figure.
"""

#%% Imports
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.figure import Figure

from oscilate import MMS

#%% Parameters of the tests
OMEGA0        = 1.0                              # natural frequency
DAMPING       = 0.05                             # damping coefficient c
STIFFNESS_NL  = 0.2                              # cubic stiffness gamma
FORCING       = 0.02                             # forcing amplitude F
OMEGA_ARC     = 1.05                             # frequency of the amplitude response curve
AMPLITUDES    = np.linspace(1e-3, 1.2, 200)      # amplitudes a where the curves are evaluated
MU            = 0.3                              # Van der Pol parameter
A_INITIAL     = 0.5                              # initial amplitude of the transient
TIMES         = np.linspace(0, 60, 400)          # times of the transient
TOL_RELATIVE  = 1e-10                            # relative tolerance of the comparisons with numpy


#%% Fixtures and helpers
@pytest.fixture(autouse=True)
def _close_figures():
    """
    Close the figures created by each test.

    Returns
    -------
    None
    """
    yield
    plt.close("all")


def _duffing_parameters(system, with_forcing=True):
    """
    Numerical values of the unscaled parameters of the Duffing oscillator, and the grid of amplitudes.

    Parameters
    ----------
    system : types.SimpleNamespace
        Duffing oscillator analysed with the MMS (see :func:`conftest._build_duffing`).
    with_forcing : bool, optional
        Include the forcing amplitude.
        Default is True.

    Returns
    -------
    param : list of tuple
        (symbol, value) pairs, as expected by the visualisation classes.
    """
    param = [(system.omega0, OMEGA0), (system.unscaled.c, DAMPING), (system.unscaled.gamma, STIFFNESS_NL),
             (system.a, AMPLITUDES)]
    if with_forcing:
        param.append((system.dyn.forcing.F, FORCING))
    return param


def _assert_close_where_defined(result, reference):
    """
    Check that two arrays are close, and undefined (nan) at the same points.

    Parameters
    ----------
    result, reference : numpy.ndarray
        Arrays to compare.

    Returns
    -------
    None
    """
    np.testing.assert_allclose(result, reference, rtol=TOL_RELATIVE, equal_nan=True)


#%% Duffing oscillator
def test_backbone_curve(duffing):
    """
    Backbone curve omega(a), against the closed form; the plot returns a figure.
    """
    system = duffing("oscillator", 1)
    bbc = MMS.visualisation.Backbone_curve(system.mms, system.ss, system.dyn, _duffing_parameters(system))
    reference = OMEGA0 + 3*STIFFNESS_NL*AMPLITUDES**2/(8*OMEGA0)
    _assert_close_where_defined(bbc.omega, reference)
    assert bbc.omegaMMS == pytest.approx(OMEGA0)
    assert isinstance(bbc.plot(), Figure)


def test_frequency_response_curve(duffing, duffing_stability):
    """
    The two branches of the forced response and the two bifurcation curves omega(a), against the closed forms
    (undefined where the square roots are imaginary); the plot returns two figures (amplitude and phase).
    """
    system = duffing("oscillator", 1)
    ss     = duffing_stability("oscillator", 1, "polar")   # forced response with its bifurcation curves
    param  = _duffing_parameters(system)
    bbc = MMS.visualisation.Backbone_curve(system.mms, system.ss, system.dyn, param)
    frc = MMS.visualisation.Frequency_response_curve(system.mms, ss, system.dyn, param)

    backbone = OMEGA0 + 3*STIFFNESS_NL*AMPLITUDES**2/(8*OMEGA0)
    with np.errstate(invalid="ignore"):
        radical_frc = np.sqrt(FORCING**2/(4*OMEGA0**2*AMPLITUDES**2) - DAMPING**2/4)
        radical_bif = np.sqrt(9*STIFFNESS_NL**2*AMPLITUDES**4/(64*OMEGA0**2) - DAMPING**2/4)
    _assert_close_where_defined(frc.omega[0], backbone - radical_frc)
    _assert_close_where_defined(frc.omega[1], backbone + radical_frc)
    _assert_close_where_defined(frc.omega_bif[0], 2*backbone - OMEGA0 - radical_bif)
    _assert_close_where_defined(frc.omega_bif[1], 2*backbone - OMEGA0 + radical_bif)
    figures = frc.plot(ss=ss, bbc=bbc)
    assert len(figures) == 2
    assert all(isinstance(figure, Figure) for figure in figures)


def test_amplitude_response_curve(duffing):
    """
    Forcing amplitude F(a) at a fixed frequency, against the closed form; the plot returns two figures
    (amplitude and phase).
    """
    system = duffing("oscillator", 1)
    param  = _duffing_parameters(system, with_forcing=False) + [(system.mms.omega, OMEGA_ARC)]
    arc    = MMS.visualisation.Amplitude_response_curve(system.mms, system.ss, system.dyn, param)

    sigma = OMEGA_ARC - OMEGA0
    reference = np.sqrt(OMEGA0**2*DAMPING**2*AMPLITUDES**2
                        + AMPLITUDES**2*(3*STIFFNESS_NL*AMPLITUDES**2 - 8*OMEGA0*sigma)**2/16)
    _assert_close_where_defined(arc.F, reference)
    figures = arc.plot(ss=system.ss)
    assert len(figures) == 2
    assert all(isinstance(figure, Figure) for figure in figures)


#%% Van der Pol oscillator
def test_limit_cycle(van_der_pol):
    """
    Limit cycle of amplitude 2 over one period 2 pi / omega0: x reaches +/- 2; the plots return figures.
    """
    param = [(van_der_pol.omega0, OMEGA0), (van_der_pol.mu_unscaled, MU)]
    lc = MMS.visualisation.Limit_cycle(van_der_pol.mms, van_der_pol.ss, param)
    assert lc.a == pytest.approx(2.0)
    assert lc.t[-1] == pytest.approx(2*np.pi/OMEGA0)
    assert np.max(np.abs(lc.x)) == pytest.approx(2.0, rel=1e-4)
    assert isinstance(lc.plot_PP(), Figure)
    assert isinstance(lc.plot_time(), Figure)


def test_transient_response(van_der_pol):
    """
    Transient amplitude a(t) from a_i = 0.5, against the closed form; the plots return figures.
    """
    transient = van_der_pol.mms.sol_transient
    a_initial    = list(transient.IC["a"].values())[0]
    beta_initial = list(transient.IC["beta"].values())[0]
    param = [(van_der_pol.omega0, OMEGA0), (van_der_pol.mu_unscaled, MU), (van_der_pol.mms.t, TIMES),
             (a_initial, A_INITIAL), (beta_initial, 0.0)]
    response = MMS.visualisation.Transient_response(van_der_pol.mms, param)

    reference = 2/np.sqrt(1 + (4/A_INITIAL**2 - 1)*np.exp(-MU*TIMES))
    _assert_close_where_defined(response.a, reference)
    assert isinstance(response.plot_PP(), Figure)
    assert isinstance(response.plot_time(), Figure)
