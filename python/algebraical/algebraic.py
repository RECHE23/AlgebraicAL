r"""Real algebraic numbers, exact: :class:`RealAlgebraic`, a rational or an irrational root of an irreducible integer
polynomial, held by an isolating interval.

:meth:`RealAlgebraic.roots` gives the distinct real roots of a polynomial (its coefficients from the constant up, as in
:mod:`algebraical.poly`); the four operations, the comparisons and the hash are exact, the sum and the product of two
irrationals coming from resultants. A Python ``int``, ``Fraction`` or ``Decimal`` mixes in.

    from algebraical.algebraic import RealAlgebraic

    two, three = RealAlgebraic.roots([-2, 0, 1])[1], RealAlgebraic.roots([-3, 0, 1])[1]   # √2, √3
    (two + three).minimal_polynomial          # [1, 0, -10, 0, 1]
    (two + three) * (three - two) == 1        # True
    str(two * three)                          # '2.4494897427831781e0', √6
    (two * two).as_fraction()                 # Fraction(2, 1)
    RealAlgebraic(2) ** Fraction(1, 3)        # ∛2, minimal polynomial [-2, 0, 0, 1]
    (two + 1) ** 5                            # minimal polynomial [-1, -82, 1]

A division by zero raises ``ZeroDivisionError`` (``0 ** -1`` too); ``as_fraction`` of an irrational, the roots of zero
and an even root of a negative number raise ``ValueError``; an exponent or a degree past 64 bits ``OverflowError``.
"""
import math
from decimal import Decimal
from fractions import Fraction
from numbers import Rational
from typing import Any, Union

from algebraical import _algebraical
from algebraical.poly import Coefficients, _Ring
from algebraical.real import Ball, BigFloat

__all__ = ["RealAlgebraic"]

_Value = tuple[list[int], tuple[int, int], tuple[int, int]]
Operand = Union["RealAlgebraic", Rational, int, Decimal]


class RealAlgebraic:
    """A real algebraic number.

    Args:
        value: A rational: an ``int``, a ``Fraction``, or anything ``Fraction`` accepts (``"1/3"``, ``Decimal``, a
            ``float`` exactly); or another RealAlgebraic.
    """

    __slots__ = ("_value",)

    def __init__(self, value: Union[Operand, float, str] = 0) -> None:
        if isinstance(value, RealAlgebraic):
            self._value: _Value = value._value
            return
        exact = Fraction(value)
        terms = (exact.numerator, exact.denominator)
        self._value = ([-exact.numerator, exact.denominator], terms, terms)

    @classmethod
    def _of(cls, value: _Value) -> "RealAlgebraic":
        out = cls.__new__(cls)
        out._value = value
        return out

    @classmethod
    def roots(cls, coefficients: Coefficients) -> list["RealAlgebraic"]:
        """Return the distinct real roots of a polynomial over the integers or the rationals, increasing.

        Raises:
            ValueError: the polynomial is zero.
        """
        ring = _Ring((coefficients,), None)
        return [cls._of(v) for v in _algebraical.algebraic_roots(ring.kind, ring.inputs[0])]

    @property
    def minimal_polynomial(self) -> list[int]:
        """The minimal polynomial's coefficients from the constant up: irreducible, primitive, the last positive."""
        return list(self._value[0])

    @property
    def degree(self) -> int:
        """The minimal polynomial's degree, 1 for a rational."""
        return len(self._value[0]) - 1

    @property
    def interval(self) -> tuple[Fraction, Fraction]:
        """The isolating interval: open, with dyadic ends, holding the number and no other root of the minimal
        polynomial; both ends the number itself for a rational."""
        return Fraction(*self._value[1]), Fraction(*self._value[2])

    def is_rational(self) -> bool:
        """Whether the number is rational."""
        return self.degree == 1

    def as_fraction(self) -> Fraction:
        """Return the number as a ``Fraction``.

        Raises:
            ValueError: it is irrational.
        """
        if not self.is_rational():
            raise ValueError("as_fraction: the number is irrational")
        return Fraction(*self._value[1])

    def to_ball(self, precision: int = 53) -> Ball:
        """Return a :class:`algebraical.real.Ball` of ``precision`` bits holding the number."""
        return Ball._of(_algebraical.algebraic_ball(self._value, precision))

    def to_string(self, digits: int = 17) -> str:
        """Return the number in text: a rational as ``p/q``, an irrational in decimal scientific notation correctly
        rounded to ``digits`` significant digits."""
        return _algebraical.algebraic_text(self._value, digits)

    def __str__(self) -> str:
        return self.to_string()

    def __repr__(self) -> str:
        if self.is_rational():
            return f"RealAlgebraic(Fraction({self._value[1][0]}, {self._value[1][1]}))"
        low, high = self.interval
        return f"RealAlgebraic(root of {self.minimal_polynomial} in ({low}, {high}) ≈ {self.to_string(10)})"

    def __float__(self) -> float:
        return _algebraical.algebraic_double(self._value)

    def __bool__(self) -> bool:
        return not (self.is_rational() and self._value[1][0] == 0)

    def __hash__(self) -> int:
        if self.is_rational():
            return hash(self.as_fraction())
        return hash(tuple(self._value[0]))  # equal numbers share their minimal polynomial

    @staticmethod
    def _operand(other: object) -> Any:
        if isinstance(other, RealAlgebraic):
            return other
        if isinstance(other, (int, Rational, Decimal)):
            return RealAlgebraic(other)
        return None

    def _compare(self, other: object) -> Any:
        """−1, 0 or 1; NaN when unordered (every comparison false); None for a type it does not compare with. A
        float or a BigFloat compares exactly, as a Decimal does; their infinities and NaN too."""
        if isinstance(other, (float, Decimal, BigFloat)):
            if isinstance(other, BigFloat):
                finite, nan, negative = other.is_finite(), other.is_nan(), other.is_negative()
            elif isinstance(other, Decimal):
                finite, nan, negative = other.is_finite(), other.is_nan(), other.is_signed()
            else:
                finite, nan, negative = math.isfinite(other), math.isnan(other), other < 0
            if nan:
                return math.nan
            if not finite:
                return 1 if negative else -1
            if not isinstance(other, Decimal):
                other = Fraction(*other.as_integer_ratio())
        operand = self._operand(other)
        if operand is None:
            return None
        return _algebraical.algebraic_compare(self._value, operand._value)

    def __eq__(self, other: object) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else bool(order == 0)

    def __lt__(self, other: Operand) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else bool(order < 0)

    def __le__(self, other: Operand) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else bool(order <= 0)

    def __gt__(self, other: Operand) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else bool(order > 0)

    def __ge__(self, other: Operand) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else bool(order >= 0)

    def __neg__(self) -> "RealAlgebraic":
        return RealAlgebraic._of(_algebraical.algebraic_op("neg", self._value, None))

    def __pos__(self) -> "RealAlgebraic":
        return self

    def __abs__(self) -> "RealAlgebraic":
        return -self if self < 0 else self

    def reciprocal(self) -> "RealAlgebraic":
        """Return ``1 / x``.

        Raises:
            ZeroDivisionError: ``x`` is zero.
        """
        return RealAlgebraic._of(_algebraical.algebraic_op("inv", self._value, None))

    def root(self, n: int) -> "RealAlgebraic":
        """Return the real ``n``-th root: the only one for an odd ``n``, the nonnegative one for an even ``n``.

        Raises:
            ValueError: ``n`` is not positive, or ``n`` is even and ``x`` negative.
        """
        if isinstance(n, bool) or not isinstance(n, int):
            raise TypeError("RealAlgebraic.root: the degree must be an int")
        if n < 1:
            raise ValueError("RealAlgebraic.root: the degree must be positive")
        return RealAlgebraic._of(_algebraical.algebraic_op("root", self._value, RealAlgebraic(n)._value))

    def __pow__(self, exponent: Union[int, Rational]) -> "RealAlgebraic":
        """Return ``x ** e`` for an integer or a rational ``e = p / q`` in lowest terms: ``(x^(1/q))^p``, the real
        root of :meth:`root` to the power ``p``.

        Raises:
            ZeroDivisionError: ``x`` is zero and ``e`` negative.
            ValueError: ``q`` is even and ``x`` negative.
        """
        if isinstance(exponent, bool) or not isinstance(exponent, (int, Rational)):
            return NotImplemented
        e = Fraction(exponent)
        base = self if e.denominator == 1 else self.root(e.denominator)
        return RealAlgebraic._of(_algebraical.algebraic_op("pow", base._value, RealAlgebraic(e.numerator)._value))

    def _binary(self, name: str, other: object, reflected: bool) -> Any:
        operand = self._operand(other)
        if operand is None:
            return NotImplemented
        left, right = (operand, self) if reflected else (self, operand)
        return RealAlgebraic._of(_algebraical.algebraic_op(name, left._value, right._value))

    def __add__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("add", other, False)  # type: ignore[no-any-return]

    def __radd__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("add", other, True)  # type: ignore[no-any-return]

    def __sub__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("sub", other, False)  # type: ignore[no-any-return]

    def __rsub__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("sub", other, True)  # type: ignore[no-any-return]

    def __mul__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("mul", other, False)  # type: ignore[no-any-return]

    def __rmul__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("mul", other, True)  # type: ignore[no-any-return]

    def __truediv__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("div", other, False)  # type: ignore[no-any-return]

    def __rtruediv__(self, other: Operand) -> "RealAlgebraic":
        return self._binary("div", other, True)  # type: ignore[no-any-return]
