# -*- coding: utf-8 -*-
r"""
Tests of the sympy helpers (:mod:`oscilate.sympy_functions`).

The helpers are checked on small hand-made expressions whose result is known:

* :func:`sub_deep`: chained substitutions, which a single :meth:`subs` pass does not complete;
* :func:`solve_poly2`: the roots are checked by substitution in the polynomial (independent of the formula
  used), for the polynomial forms it handles, including negative powers;
* :func:`polynomial_terms`, :func:`check_solvability`, :func:`get_exponent`: terms and degrees of polynomials;
* :func:`get_block_diagonal_indices`, :func:`is_block_diagonal`: hand-written block matrices;
* :func:`sympy_to_numpy`: comparison with the same expression written with numpy.
"""

#%% Imports
import numpy as np
import pytest
from sympy import Matrix, Rational, simplify, sqrt, symbols

from oscilate import sympy_functions as sfun

#%% Symbols of the tests
x, y, z    = symbols("x y z")
p, q, r    = symbols("p q r", positive=True)


#%% Helpers
def _is_root(poly, variable, root):
    """
    Check that a value is a root of a polynomial.

    Parameters
    ----------
    poly : sympy.Expr
        Polynomial (possibly with negative powers of `variable`).
    variable : sympy.Expr
        Variable of the polynomial.
    root : sympy.Expr
        Candidate root.

    Returns
    -------
    is_root : bool
        True if `poly` simplifies to 0 when `variable` is replaced by `root`.
    """
    return simplify(poly.subs(variable, root)) == 0


#%% Deep substitutions
def test_sub_deep_completes_chained_substitutions():
    """
    y -> z then x -> y + 1: a single subs pass leaves y, sub_deep goes on until nothing changes.
    """
    substitutions = [(y, 2*z), (x, y + 1)]
    assert x.subs(substitutions) == y + 1
    assert sfun.sub_deep(x, substitutions) == 2*z + 1


#%% Polynomials of degree 2
@pytest.mark.parametrize("poly", [p*x**2 + q*x - r, x**2 - 3*x + 2, p*x**2 - q])
def test_solve_poly2_roots(poly):
    """
    The two roots returned are roots of the polynomial (full quadratic, and without the linear term).
    """
    roots = sfun.solve_poly2(poly, x)
    assert len(roots) == 2
    assert all(_is_root(poly, x, root) for root in roots)


def test_solve_poly2_distinct_roots_of_x2_minus_3x_plus_2():
    """
    x^2 - 3x + 2 = (x - 1)(x - 2): roots 1 and 2, in increasing order.
    """
    assert sfun.solve_poly2(x**2 - 3*x + 2, x) == [1, 2]


def test_solve_poly2_negative_powers():
    """
    p x + q + r / x is a quadratic once multiplied by x: its roots are returned.
    """
    poly  = p*x + q - r/x
    roots = sfun.solve_poly2(poly, x)
    assert len(roots) == 2
    assert all(_is_root(poly, x, root) for root in roots)


def test_solve_poly2_linear():
    """
    p x - q: the single root q / p.
    """
    assert sfun.solve_poly2(p*x - q, x) == [q/p]


def test_solve_poly2_in_a_power_of_the_variable():
    """
    Biquadratic polynomial solved for x^2 (as done for the bifurcation curves in a_i^2): x^4 - 3 x^2 + 2 gives
    x^2 = 1 and x^2 = 2.
    """
    roots = sfun.solve_poly2(x**4 - 3*x**2 + 2, x**2)
    assert sorted(roots) == [1, 2]


def test_solve_poly2_rejects_higher_degrees():
    """
    A cubic is not solved: None is returned.
    """
    assert sfun.solve_poly2(x**3 + x + 1, x) is None


#%% Terms and degrees of polynomials
def test_polynomial_terms_removes_negative_powers():
    """
    x + 1/x is multiplied by x: terms x^2 and 1, with coefficients 1.
    """
    assert sfun.polynomial_terms(x + 1/x, x) == {x**2: 1, 1: 1}


@pytest.mark.parametrize("poly, solvable", [
    (p*x**2 + q*x + r, True),
    (p*x**2 + q, True),
    (p*x + q, True),
    (p*x + q/x, True),           # x^2 + q/p once multiplied by x
    (x**3 + x + 1, False),
    (x**4 + x**2 + 1, False),
])
def test_check_solvability(poly, solvable):
    """
    Only polynomials of degree 1 or 2 (after removal of the negative powers) are solvable.
    """
    assert sfun.check_solvability(poly, x) == solvable


@pytest.mark.parametrize("expr, exponent", [
    (Rational(3), 0),
    (x, 1),
    (x**3, 3),
    (x**Rational(1, 2), Rational(1, 2)),
    (x**-2, -2),
    (y, float("inf")),
])
def test_get_exponent(expr, exponent):
    """
    Exponent of x in x^n, 0 for a number, infinity for an expression that is not a power of x.
    """
    assert sfun.get_exponent(expr, x) == exponent


#%% Block-diagonal matrices
def test_get_block_diagonal_indices():
    """
    Indices of the two 2x2 diagonal blocks of a 4x4 matrix.
    """
    matrix  = Matrix.zeros(4, 4)
    indices = sfun.get_block_diagonal_indices(matrix, 2)
    assert indices == [(0, 0), (0, 1), (1, 0), (1, 1), (2, 2), (2, 3), (3, 2), (3, 3)]


def test_is_block_diagonal():
    """
    A matrix with two 2x2 blocks is block-diagonal by blocks of 2, not after a coupling term is added, and not
    for block sizes that do not add up to its size.
    """
    matrix = Matrix([[1, x, 0, 0],
                     [y, 2, 0, 0],
                     [0, 0, 3, z],
                     [0, 0, x, 4]])
    assert sfun.is_block_diagonal(matrix, 2)
    assert sfun.is_block_diagonal(matrix, [2, 2])
    assert not sfun.is_block_diagonal(matrix, [1, 3])
    assert not sfun.is_block_diagonal(matrix, [2, 1])

    coupled = matrix.copy()
    coupled[0, 3] = x
    assert not sfun.is_block_diagonal(coupled, 2)


#%% Conversion to numpy
def test_sympy_to_numpy():
    """
    p x^2 + sqrt(x) evaluated on an array, against numpy.
    """
    values = np.array([0.0, 1.0, 2.5])
    param  = {"p": (p, 2.0), "x": (x, values)}
    result = sfun.sympy_to_numpy(p*x**2 + sqrt(x), param)
    assert np.allclose(result, 2.0*values**2 + np.sqrt(values))


def test_sympy_to_numpy_symbols_with_latex_names():
    r"""
    Symbols named with LaTeX (\omega_0, \tilde{\gamma}), as in the package, can be evaluated.
    """
    omega0, gamma = symbols(r"\omega_0 \tilde{\gamma}", positive=True)
    param  = {"omega0": (omega0, 2.0), "gamma": (gamma, 3.0)}
    assert sfun.sympy_to_numpy(omega0*gamma, param) == pytest.approx(6.0)
