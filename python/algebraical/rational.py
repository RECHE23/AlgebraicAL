"""Rational approximation and continued fractions. Arguments are any rational number ``fractions.Fraction`` accepts
(``int``, ``Fraction``, ``float`` exactly, ``Decimal``, or text such as ``"355/113"`` or ``"3.14"``); results are
``Fraction`` (or ``int`` for the terms of a continued fraction)."""
from collections.abc import Iterable
from decimal import Decimal
from fractions import Fraction
from numbers import Rational
from typing import SupportsIndex, Union

from algebraical import _algebraical

RationalLike = Union[Rational, int, float, Decimal, str]

__all__ = ["continued_fraction", "from_continued_fraction", "convergents", "limit_denominator", "simplest_between"]


def _terms(x: RationalLike) -> tuple[int, int]:
    value = x if isinstance(x, Fraction) else Fraction(x)
    return value.numerator, value.denominator


def _fraction(terms: tuple[int, int]) -> Fraction:
    return Fraction(*terms)


def continued_fraction(x: RationalLike) -> list[int]:
    """Return the regular continued fraction ``[a0, a1, ..., ak]`` of ``x``: ``a0 = floor(x)``, the other terms
    positive, the last above 1 unless it is the only one."""
    return _algebraical.continued_fraction(*_terms(x))


def from_continued_fraction(terms: Iterable[SupportsIndex]) -> Fraction:
    """Return the value of the continued fraction ``[a0; a1, ..., ak]``, any integers.

    Raises:
        ValueError: there is no term.
        ZeroDivisionError: a denominator vanishes along the way.
    """
    return _fraction(_algebraical.from_continued_fraction(terms))


def convergents(x: RationalLike) -> list[Fraction]:
    """Return the convergents of ``x``, the values of the prefixes of its continued fraction (the last is ``x``)."""
    return [_fraction(c) for c in _algebraical.convergents(*_terms(x))]


def limit_denominator(x: RationalLike, max_denominator: SupportsIndex = 1000000) -> Fraction:
    """Return the closest rational to ``x`` with a denominator at most ``max_denominator`` (as
    ``Fraction.limit_denominator``).

    Raises:
        ValueError: ``max_denominator`` is not positive.
    """
    return _fraction(_algebraical.limit_denominator(*_terms(x), max_denominator))


def simplest_between(low: RationalLike, high: RationalLike) -> Fraction:
    """Return the rational of smallest denominator in the closed interval ``[low, high]`` (of smallest absolute
    numerator among those).

    Raises:
        ValueError: ``low > high``.
    """
    return _fraction(_algebraical.simplest_between(*_terms(low), *_terms(high)))
