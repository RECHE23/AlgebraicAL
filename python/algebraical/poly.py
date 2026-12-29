"""Polynomials in one variable, exact: products, division, GCDs, resultants, discriminants, square-free decompositions,
factorisations, roots and real roots.

A polynomial is a sequence of its coefficients **from the constant up** (``[1, -2, 0, 3]`` is ``3x³ − 2x + 1``; an empty
sequence, or zeros only, is zero). The ring follows from the arguments:

* ``modulus=n`` — the residues modulo ``n`` (``GF(p)`` modulo a prime): coefficients are ``int``, results are ``int`` in
  ``[0, n)``; factorisation, roots and irreducibility need a prime;
* otherwise, the rationals when a coefficient is not an integer (any value ``fractions.Fraction`` accepts), results
  ``Fraction``; else the integers, results ``int``.

    from algebraical import poly
    poly.factor([-1, 0, 0, 0, 1])                # (1, [([-1, 1], 1), ([1, 1], 1), ([1, 0, 1], 1)])
    poly.factor([-1, 0, 0, 0, 1], modulus=5)     # (1, [([1, 1], 1), ([2, 1], 1), ([3, 1], 1), ([4, 1], 1)])
    poly.roots([-2, 3, 1, 2])                    # [(Fraction(1, 2), 1)]
    poly.real_roots([-2, 0, 1])                  # [(Fraction(-8, 1), Fraction(0, 1), 1),
                                                 #  (Fraction(0, 1), Fraction(8, 1), 1)]: −√2 and √2 isolated
    poly.real_roots([-2, 0, 1], 64)              # ±√2 as algebraical.real.Ball of 64 bits, each with its multiplicity

A division by zero raises ``ZeroDivisionError``, as for Python's ``int`` and ``Fraction``; another value outside a
function's domain (a composite modulus where a prime is needed, roots of zero) raises ``ValueError``.
"""
import operator
from collections.abc import Iterable
from decimal import Decimal
from fractions import Fraction
from numbers import Rational
from typing import Any, Optional, SupportsIndex, Union, overload

from algebraical import _algebraical
from algebraical.real import Ball

Coefficient = Union[Rational, int, float, Decimal, str]
Coefficients = Iterable[Coefficient]
Polynomial = list[Any]  # list[int] over the integers and the residues, list[Fraction] over the rationals
Factorisation = tuple[Any, list[tuple[Polynomial, int]]]

__all__ = ["mul", "div_rem", "gcd", "gcdext", "resultant", "discriminant", "square_free", "factor", "roots",
           "real_roots", "complex_roots", "is_irreducible"]

_INTEGERS, _RATIONALS, _RESIDUES = 0, 1, 2


def _fraction(c: Coefficient) -> Fraction:
    return c if isinstance(c, Fraction) else Fraction(c)


def _exact(c: Coefficient) -> Union[int, Fraction]:
    """An int as it is, which has a numerator and a denominator of its own; any other value as a Fraction."""
    return c if isinstance(c, int) else _fraction(c)


class _Ring:
    """The ring of a call, its coefficients in the engine's form, and the conversion of its results."""

    def __init__(self, polynomials: tuple[Coefficients, ...], modulus: Optional[SupportsIndex], field: bool = False):
        if modulus is not None:
            self.kind, self.modulus = _RESIDUES, operator.index(modulus)
            self.inputs: list[list[Any]] = [[operator.index(c) for c in p] for p in polynomials]  # type: ignore[arg-type]
            return
        values = [[_exact(c) for c in p] for p in polynomials]
        rational = field or any(c.denominator != 1 for p in values for c in p)
        self.modulus = 0
        if rational:
            self.kind = _RATIONALS
            self.inputs = [[(c.numerator, c.denominator) for c in p] for p in values]
        else:
            self.kind = _INTEGERS
            self.inputs = [[c.numerator for c in p] for p in values]

    def value(self, c: Any) -> Any:
        return Fraction(*c) if self.kind == _RATIONALS else c

    def polynomial(self, p: list[Any]) -> Polynomial:
        return [self.value(c) for c in p]

    def factorisation(self, out: tuple[Any, list[tuple[list[Any], int]]]) -> Factorisation:
        unit, factors = out
        return self.value(unit), [(self.polynomial(f), m) for f, m in factors]


def mul(a: Coefficients, b: Coefficients, modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the product ``a · b`` (by Kronecker's substitution past a few coefficients: one product of integers)."""
    ring = _Ring((a, b), modulus)
    return ring.polynomial(_algebraical.poly_mul(ring.kind, ring.modulus, *ring.inputs))


def div_rem(a: Coefficients, b: Coefficients, modulus: Optional[SupportsIndex] = None) -> tuple[Polynomial, Polynomial]:
    """Return the quotient and remainder ``(q, r)``, ``a = q · b + r`` with ``deg r < deg b``, over the rationals (integer
    coefficients included) or modulo ``modulus``.

    Raises:
        ZeroDivisionError: ``b`` is zero.
        ValueError: ``b``'s leading coefficient is not a unit modulo ``modulus``.
    """
    ring = _Ring((a, b), modulus, field=True)
    q, r = _algebraical.poly_div_rem(ring.kind, ring.modulus, *ring.inputs)
    return ring.polynomial(q), ring.polynomial(r)


def gcd(a: Coefficients, b: Coefficients, modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the greatest common divisor: over the integers primitive with a positive leading coefficient (times the
    GCD of the contents), otherwise monic; zero when both are zero."""
    ring = _Ring((a, b), modulus)
    return ring.polynomial(_algebraical.poly_gcd(ring.kind, ring.modulus, *ring.inputs))


def gcdext(a: Coefficients, b: Coefficients,
           modulus: Optional[SupportsIndex] = None) -> tuple[Polynomial, Polynomial, Polynomial]:
    """Return ``(g, s, t)`` with ``s · a + t · b = g``, ``g`` the monic GCD, over the rationals or modulo ``modulus``.

    Raises:
        ValueError: a remainder's leading coefficient is not a unit modulo ``modulus``.
    """
    ring = _Ring((a, b), modulus, field=True)
    g, s, t = _algebraical.poly_gcdext(ring.kind, ring.modulus, *ring.inputs)
    return ring.polynomial(g), ring.polynomial(s), ring.polynomial(t)


def resultant(a: Coefficients, b: Coefficients, modulus: Optional[SupportsIndex] = None) -> Any:
    """Return the resultant of ``a`` and ``b``, the determinant of their Sylvester matrix (zero exactly when they share
    a factor)."""
    ring = _Ring((a, b), modulus)
    return ring.value(_algebraical.poly_resultant(ring.kind, ring.modulus, *ring.inputs))


def discriminant(a: Coefficients, modulus: Optional[SupportsIndex] = None) -> Any:
    """Return the discriminant of ``a`` (zero exactly when it has a repeated root; zero for a constant)."""
    ring = _Ring((a,), modulus)
    return ring.value(_algebraical.poly_discriminant(ring.kind, ring.modulus, *ring.inputs))


def square_free(a: Coefficients, modulus: Optional[SupportsIndex] = None) -> Factorisation:
    """Return the square-free decomposition ``(unit, [(a_i, i), ...])``, ``a = unit · Π a_i^i``, the ``a_i``
    square-free and pairwise coprime, by increasing ``i``. Over the integers the unit is the content with the leading
    coefficient's sign and each ``a_i`` primitive with a positive leading coefficient; otherwise the unit is the
    leading coefficient and each ``a_i`` monic.

    Raises:
        ValueError: ``modulus`` is not prime.
    """
    ring = _Ring((a,), modulus)
    return ring.factorisation(_algebraical.poly_factor(ring.kind, ring.modulus, ring.inputs[0], False))


def factor(a: Coefficients, modulus: Optional[SupportsIndex] = None) -> Factorisation:
    """Return the factorisation into irreducibles ``(unit, [(factor, multiplicity), ...])``, normalised as by
    :func:`square_free`, the factors by degree then by coefficients: over ``GF(p)`` by Cantor and Zassenhaus's
    algorithm, over the integers by Hensel's lifting and Zassenhaus's recombination (van Hoeij's, by lattice
    reduction, from ten modular factors on), over the rationals through the integers.

    Raises:
        ValueError: ``modulus`` is not prime.
    """
    ring = _Ring((a,), modulus)
    return ring.factorisation(_algebraical.poly_factor(ring.kind, ring.modulus, ring.inputs[0], True))


def roots(a: Coefficients, modulus: Optional[SupportsIndex] = None) -> list[tuple[Any, int]]:
    """Return the roots with their multiplicities, increasing: in ``GF(p)`` (``int``) modulo a prime, otherwise the
    rational roots (``Fraction``).

    Raises:
        ValueError: ``a`` is zero, or ``modulus`` is not prime.
    """
    ring = _Ring((a,), modulus)
    found = _algebraical.poly_roots(ring.kind, ring.modulus, *ring.inputs)
    if ring.kind == _RESIDUES:
        return found
    return [(Fraction(*r), m) for r, m in found]


@overload
def real_roots(a: Coefficients, precision: None = None) -> list[tuple[Fraction, Fraction, int]]: ...
@overload
def real_roots(a: Coefficients, precision: SupportsIndex) -> list[tuple[Ball, int]]: ...
def real_roots(a: Coefficients, precision: Optional[SupportsIndex] = None) \
        -> Union[list[tuple[Fraction, Fraction, int]], list[tuple[Ball, int]]]:
    """Return the real roots of an integer or rational polynomial with their multiplicities, increasing.

    Without a precision, each root comes as ``(lower, upper, multiplicity)``: the open interval ``(lower, upper)``, its
    ends dyadic ``Fraction``, holds that root and no other, or ``lower == upper`` is the root itself (the intervals are
    disjoint, found by continued fractions and Descartes's rule of signs). With one, as ``(ball, multiplicity)``: an
    :class:`algebraical.real.Ball` of ``precision`` bits holding the root, within a few units of its last place; roots
    closer together than that precision resolves get balls of more bits, so that the balls are disjoint.

    Raises:
        ValueError: ``a`` is zero, or ``precision`` is not positive.
    """
    ring = _Ring((a,), None)
    if precision is None:
        return [(Fraction(*low), Fraction(*high), m)
                for low, high, m in _algebraical.poly_real_roots(ring.kind, ring.inputs[0], 0)]
    bits = operator.index(precision)
    if bits < 1:
        raise ValueError("real_roots: the precision must be positive")
    return [(Ball._of(b), m) for b, m in _algebraical.poly_real_roots(ring.kind, ring.inputs[0], bits)]


def complex_roots(a: Coefficients, precision: SupportsIndex) -> list[tuple[Ball, Ball, int]]:
    """Return the complex roots of an integer or rational polynomial with their multiplicities.

    Each root comes as ``(real, imaginary, multiplicity)``, two :class:`algebraical.real.Ball` of ``precision`` bits
    whose rectangle holds that root and no other: a real root's imaginary part is exactly 0 (its real part as
    :func:`real_roots` gives it); a non-real root is found by Aberth's iteration and proven by an inclusion disk
    within ``2^-precision`` of its larger part. Roots closer together than that precision resolves get balls of more
    bits, so that the rectangles are disjoint. The roots come by the midpoints of their real parts, then of their
    imaginary parts: roots of equal real part, a conjugate pair among them, in no particular order.

    Raises:
        ValueError: ``a`` is zero, or ``precision`` is not positive.
    """
    ring = _Ring((a,), None)
    bits = operator.index(precision)
    if bits < 1:
        raise ValueError("complex_roots: the precision must be positive")
    return [(Ball._of(re), Ball._of(im), m)
            for re, im, m in _algebraical.poly_complex_roots(ring.kind, ring.inputs[0], bits)]


def is_irreducible(a: Coefficients, modulus: SupportsIndex) -> bool:
    """Return whether ``a`` is irreducible modulo the prime ``modulus`` (of degree at least 1, with no factor of
    smaller degree).

    Raises:
        ValueError: ``modulus`` is not prime.
    """
    ring = _Ring((a,), modulus)
    return _algebraical.poly_is_irreducible(ring.modulus, *ring.inputs)
