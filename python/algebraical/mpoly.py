"""Sparse polynomials in several variables over the integers, the rationals or the residues modulo ``n``.

A polynomial is a ``dict`` from exponent tuples, one exponent per variable, to nonzero coefficients:
``{(2, 0): 3, (0, 1): -1}`` is ``3·x1² − x2`` (the form of SymPy's ``Poly.as_dict()``). Coefficients are ``int`` or
``Fraction``; the call is over the rationals when a coefficient is not an integer (an integral ``Fraction`` such as
``Fraction(3)`` counts as the integer 3), and with ``modulus=n`` over the residues modulo ``n`` (results then in
``[0, n)``). The empty ``dict`` is zero, in any number of variables. Results drop zero coefficients. Exponents run to
2^63 − 1: a larger one, given or met in a result, raises ``OverflowError`` in every function.

Example::

    from algebraical import mpoly
    x_plus_y = {(1, 0): 1, (0, 1): 1}
    mpoly.mul(x_plus_y, x_plus_y)        # {(2, 0): 1, (1, 1): 2, (0, 2): 1}
    mpoly.to_string(mpoly.power(x_plus_y, 7, modulus=7), ["x", "y"], modulus=7)   # 'x^7 + y^7 (mod 7)'
    mpoly.gcd({(2, 0): 1, (0, 2): -1}, mpoly.power(x_plus_y, 2))                    # {(1, 0): 1, (0, 1): 1}
    mpoly.factor({(2, 0): 2, (0, 2): -2})   # (2, [({(1, 0): 1, (0, 1): 1}, 1), ({(1, 0): 1, (0, 1): -1}, 1)])
    mpoly.groebner([{(2, 0): 1, (0, 2): 1, (0, 0): -1}, {(1, 0): 1, (0, 1): -1}], order="lex")
    # [{(1, 0): Fraction(1, 1), (0, 1): Fraction(-1, 1)}, {(0, 2): Fraction(1, 1), (0, 0): Fraction(-1, 2)}]
    # x − y and y² − 1/2: over the rationals every coefficient is a Fraction, equal to the int when integral
"""

import operator
from collections.abc import Mapping, Sequence
from fractions import Fraction
from typing import Any, Optional, SupportsIndex, Union

from . import _algebraical
from .poly import _exact

__all__ = ["mul", "divide", "gcd", "factor", "groebner", "reduce", "power", "derivative", "evaluate", "to_string"]

Coefficient = Union[int, Fraction]
Polynomial = dict[tuple[int, ...], Coefficient]

_INTEGERS, _RATIONALS, _RESIDUES = 0, 1, 2


class _Ring:
    """The ring and number of variables of a call, its polynomials in the engine's form, and its results back."""

    def __init__(self, polynomials: Sequence[Mapping[tuple[int, ...], Coefficient]],
                 modulus: Optional[SupportsIndex], extra: Sequence[Coefficient] = ()):
        lengths = {len(e) for p in polynomials for e in p}
        if len(lengths) > 1:
            raise ValueError("mpoly: exponent tuples of different lengths")
        self.variables = lengths.pop() if lengths else 0
        for p in polynomials:
            for e in p:
                if any(operator.index(k) < 0 for k in e):
                    raise ValueError("mpoly: a negative exponent")
        self.modulus = 0
        if modulus is not None:
            self.kind, self.modulus = _RESIDUES, operator.index(modulus)
            self.inputs: list[list[tuple[tuple[int, ...], Any]]] = [
                [(tuple(map(operator.index, e)), operator.index(c)) for e, c in p.items()]  # type: ignore[arg-type]
                for p in polynomials]
            self.extra: list[Any] = [operator.index(c) for c in extra]  # type: ignore[arg-type]
            return
        values = [{e: _exact(c) for e, c in p.items()} for p in polynomials]
        extras = [_exact(c) for c in extra]
        if any(c.denominator != 1 for p in values for c in p.values()) or any(c.denominator != 1 for c in extras):
            self.kind = _RATIONALS
            self.inputs = [[(tuple(map(operator.index, e)), (c.numerator, c.denominator)) for e, c in p.items()]
                           for p in values]
            self.extra = [(c.numerator, c.denominator) for c in extras]
        else:
            self.kind = _INTEGERS
            self.inputs = [[(tuple(map(operator.index, e)), c.numerator) for e, c in p.items()] for p in values]
            self.extra = [c.numerator for c in extras]

    def value(self, c: Any) -> Coefficient:
        return Fraction(*c) if self.kind == _RATIONALS else c

    def polynomial(self, terms: list[tuple[tuple[int, ...], Any]]) -> Polynomial:
        return {e: self.value(c) for e, c in terms}


def mul(a: Mapping[tuple[int, ...], Coefficient], b: Mapping[tuple[int, ...], Coefficient],
        modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the product ``a · b`` (by Johnson's heap, the terms produced in order).

    Raises:
        ValueError: the exponent tuples differ in length, or an exponent is negative.
    """
    ring = _Ring((a, b), modulus)
    return ring.polynomial(_algebraical.mpoly_mul(ring.kind, ring.modulus, ring.variables, *ring.inputs))


def divide(a: Mapping[tuple[int, ...], Coefficient], b: Mapping[tuple[int, ...], Coefficient],
           modulus: Optional[SupportsIndex] = None) -> Optional[Polynomial]:
    """Return the quotient ``a / b`` when ``b`` divides ``a``, else ``None`` (Monagan and Pearce's heap division).

    Over the integers every quotient coefficient must be an integer: ``divide({(1,): 3}, {(1,): 2})`` is ``None``.

    Raises:
        ZeroDivisionError: ``b`` is zero.
        ValueError: the exponent tuples differ in length, an exponent is negative, or modulo ``n`` the leading
            coefficient of ``b`` is not a unit.
    """
    ring = _Ring((a, b), modulus)
    terms = _algebraical.mpoly_divide(ring.kind, ring.modulus, ring.variables, *ring.inputs)
    return None if terms is None else ring.polynomial(terms)


def gcd(a: Mapping[tuple[int, ...], Coefficient], b: Mapping[tuple[int, ...], Coefficient],
        modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the greatest common divisor of ``a`` and ``b``; ``{}`` when both are zero.

    Over the integers its leading coefficient (in lexicographic order) is positive and its content the GCD of the
    contents (Zippel's sparse modular method); over the rationals and modulo a prime it is monic (Zippel's method too,
    for a prime below 2**62).

    Raises:
        ValueError: the exponent tuples differ in length, an exponent is negative, or the modulus is neither prime
            nor 1.
        OverflowError: the method needs the dense form of a polynomial in one variable whose degree passes the
            largest array (from 2**32 on, on a 32-bit build).
    """
    ring = _Ring((a, b), modulus)
    return ring.polynomial(_algebraical.mpoly_gcd(ring.kind, ring.modulus, ring.variables, *ring.inputs))


def factor(a: Mapping[tuple[int, ...], Coefficient],
           modulus: Optional[SupportsIndex] = None) -> tuple[Coefficient, list[tuple[Polynomial, int]]]:
    """Return the factorisation into irreducibles ``(unit, [(factor, multiplicity), ...])`` over the integers, the
    rationals or, given a prime ``modulus``, GF(p): over the integers the unit is the content with the leading
    coefficient's sign (in lexicographic order) and the factors are primitive with positive leading coefficients;
    over a field the unit is the leading coefficient and the factors are monic. The factors come by total degree,
    then by their text. ``(0, [])`` for zero.

    The method: the content and the square-free parts in a main variable by GCDs (Yun's algorithm, in
    characteristic p too), then for each part a point of the other variables, the univariate image factored, and
    Wang's lifting of its factors with their leading coefficients imposed (a recombination of the factors lifted as
    power series when the image splits further). Over a field too small for any point to serve, Kronecker's
    substitution.

    Time: a recombination tries products of subsets of the image's factors, so that the number of products tried can
    grow exponentially with the number of those factors, even far below Kronecker's limit of degree 2^20. Over GF(2)
    and the other small fields, where an image splits into many factors, a product in four variables can take
    minutes. Ctrl-C stops the call.

    Raises:
        ValueError: the exponent tuples differ in length, an exponent is negative, or the modulus is not prime.
        OverflowError: over a field too small for any point to serve, Kronecker's substitution would pass degree
            2^20; the method needs the dense form of a polynomial in one variable whose degree passes the largest
            array, or a multiplicity passes the largest size (both from 2**32 on, on a 32-bit build).
    """
    ring = _Ring((a,), modulus)
    unit, factors = _algebraical.mpoly_factor(ring.kind, ring.modulus, ring.variables, *ring.inputs)
    return ring.value(unit), [(ring.polynomial(f), m) for f, m in factors]


_ORDERS = {"lex": 0, "grlex": 1, "grevlex": 2}


def _field(polynomials: Sequence[Mapping[tuple[int, ...], Coefficient]], modulus: Optional[SupportsIndex],
           order: str) -> tuple[_Ring, int]:
    if order not in _ORDERS:
        raise ValueError(f"mpoly: unknown monomial order {order!r} (lex, grlex or grevlex)")
    ring = _Ring(polynomials, modulus)
    if ring.kind == _INTEGERS:  # a field: the rationals
        ring.kind = _RATIONALS
        ring.inputs = [[(e, (c, 1)) for e, c in p] for p in ring.inputs]
    return ring, _ORDERS[order]


def groebner(polynomials: Sequence[Mapping[tuple[int, ...], Coefficient]], order: str = "grevlex",
             modulus: Optional[SupportsIndex] = None) -> list[Polynomial]:
    """Return the reduced Gröbner basis of the ideal the polynomials generate, in a monomial order.

    Over the rationals (``int`` coefficients included) or modulo a prime: Buchberger's algorithm with Gebauer and
    Möller's criteria, or Faugère's F4 modulo a prime below ``2**62`` in ``"grlex"`` or ``"grevlex"``; over the
    rationals in ``"grevlex"`` (or ``"grlex"`` for homogeneous polynomials), the multimodular method on F4's bases, its
    result proven; for a zero-dimensional ideal in ``"lex"`` (or ``"grlex"``), that in ``"grevlex"`` and FGLM's
    change of order. The basis is unique for the ideal and the order: its elements monic, sorted by leading monomial,
    the greatest first; ``[]`` for the zero ideal and ``[{(0, …, 0): 1}]`` for the whole ring. Coefficients come back as
    ``Fraction`` over the rationals. It runs without the GIL and stops at Ctrl-C with ``KeyboardInterrupt``.

    Raises:
        ValueError: the exponent tuples differ in length, an exponent is negative, the order is unknown, or the modulus
            is neither prime nor 1.
    """
    ring, code = _field(polynomials, modulus, order)
    return [ring.polynomial(p) for p in _algebraical.mpoly_groebner(ring.kind, ring.modulus, ring.variables, code,
                                                                    ring.inputs)]


def reduce(f: Mapping[tuple[int, ...], Coefficient], basis: Sequence[Mapping[tuple[int, ...], Coefficient]],
           order: str = "grevlex", modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the normal form of ``f`` by the list ``basis``: the remainder of the multivariate division in ``order``.

    For a Gröbner basis (in the same order) it is unique, and ``{}`` exactly when ``f`` lies in the ideal. It runs
    without the GIL and stops at Ctrl-C with ``KeyboardInterrupt``.

    Raises:
        ValueError: the exponent tuples differ in length, an exponent is negative, the order is unknown, or, modulo
            ``n``, a leading coefficient of ``basis`` is not a unit (a composite ``n`` serves otherwise:
            ``reduce({(1,): 1}, [{(1,): 1, (0,): 1}], modulus=6)`` is ``{(0,): 5}``).
    """
    ring, code = _field([f, *basis], modulus, order)
    return ring.polynomial(_algebraical.mpoly_reduce(ring.kind, ring.modulus, ring.variables, code, ring.inputs[0],
                                                     ring.inputs[1:]))


def power(a: Mapping[tuple[int, ...], Coefficient], e: SupportsIndex,
          modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return ``a^e`` (1 for ``e = 0``, in ``a``'s variables).

    ``power({}, 0)`` is ``{(): 1}``, in no variable, since nothing tells how many zero has: it does not mix with
    polynomials in variables.

    Raises:
        ValueError: ``e`` is negative, or the exponent tuples are not valid.
    """
    exponent = operator.index(e)
    if exponent < 0:
        raise ValueError("mpoly.power: a negative exponent")
    ring = _Ring((a,), modulus)
    return ring.polynomial(_algebraical.mpoly_pow(ring.kind, ring.modulus, ring.variables, ring.inputs[0], exponent))


def derivative(a: Mapping[tuple[int, ...], Coefficient], variable: SupportsIndex,
               modulus: Optional[SupportsIndex] = None) -> Polynomial:
    """Return the derivative of ``a`` in the variable ``variable``, from 0: ``{}`` for zero, whatever the variable.

    Raises:
        ValueError: there is no such variable (a negative one, or past ``a``'s), or the exponent tuples are not valid.
    """
    ring = _Ring((a,), modulus)
    index = operator.index(variable)
    if not a and index >= 0:  # zero has every number of variables
        return {}
    if not 0 <= index < ring.variables:
        raise ValueError("mpoly.derivative: no such variable")
    return ring.polynomial(_algebraical.mpoly_derivative(ring.kind, ring.modulus, ring.variables, ring.inputs[0], index))


def evaluate(a: Mapping[tuple[int, ...], Coefficient], point: Sequence[Coefficient],
             modulus: Optional[SupportsIndex] = None) -> Coefficient:
    """Return the value of ``a`` at ``point``, one value per variable.

    Raises:
        ValueError: ``point`` has not one value per variable, or the exponent tuples are not valid.
    """
    ring = _Ring((a,), modulus, point)
    if a and len(point) != ring.variables:
        raise ValueError("mpoly.evaluate: not one value per variable")
    variables = ring.variables if a else len(point)
    return ring.value(_algebraical.mpoly_evaluate(ring.kind, ring.modulus, variables, ring.inputs[0], ring.extra))


def to_string(a: Mapping[tuple[int, ...], Coefficient], names: Optional[Sequence[str]] = None,
              modulus: Optional[SupportsIndex] = None) -> str:
    """Return ``a`` in text, the greatest term first in the lexicographic order: ``3*x^2*y - z + 1``, the variables
    named ``x1``, ``x2``… unless ``names`` gives one name per variable; over the residues `` (mod n)`` follows.

    Raises:
        ValueError: ``names`` is not one per variable, or the exponent tuples are not valid.
    """
    ring = _Ring((a,), modulus)
    given = list(names) if names is not None else []
    if given and a and len(given) != ring.variables:
        raise ValueError("mpoly.to_string: not one name per variable")
    variables = ring.variables if a else len(given)
    return str(_algebraical.mpoly_text(ring.kind, ring.modulus, variables, ring.inputs[0], given))
