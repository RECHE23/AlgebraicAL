r"""Correctly rounded binary floating point (:class:`BigFloat`) and midpoint-radius balls (:class:`Ball`).

A :class:`BigFloat` ``±m·2^e`` has a precision of its own, 1 to 2^31 − 1 bits, and the values of IEEE 754 (NaN, ±∞,
±0). :func:`add`, :func:`sub`, :func:`mul`, :func:`div`, :func:`sqrt`, :func:`rounded` and the elementary functions take
the result's precision and a rounding, one of :data:`ROUNDINGS`, and are correctly rounded (as are the special
functions :func:`gamma`, :func:`lgamma`, :func:`digamma`, :func:`erf` and :func:`erfc`): the exact result rounded
once (a fraction that is not dyadic, such as 1/3, and decimal text, such as ``"0.1"``, are first rounded to nearest at
that precision, or at 53 bits, whatever the rounding asked). The
precision defaults to the largest of the operands'. A Python number becomes a BigFloat of 53 bits, or more
to hold an ``int`` or a dyadic fraction exactly (another fraction is rounded to nearest at 53 bits). The operators
round to nearest at the larger precision of two BigFloats, or at the BigFloat's when a Python number is mixed in
(taken exactly, or a non-dyadic fraction rounded to nearest at the BigFloat's precision).

A :class:`Ball` ``[m ± r]`` holds every real within ``r`` of ``m``. Arithmetic and the functions return a ball that
holds the image of every point of their operands' balls, so an error bound travels with a computation; a ball that
meets a pole or leaves a domain gives an indeterminate one (``nan +/- inf``), which holds every value.

    from fractions import Fraction
    from algebraical.real import BigFloat, Ball, exp, pi

    pi(100)                                  # BigFloat('3.1415926535897932384626433832793e0', precision=100)
    exp(BigFloat(1), 60, "toward_negative")  # e rounded down to 60 bits
    third = Ball(Fraction(1, 3), precision=64)
    (third + third + third).contains(1)      # True

A value outside a function's domain gives NaN (as IEEE 754 has it); an exponent past ±2^61 raises ``OverflowError``; a
precision of 0 or past 2^31 − 1, or an unknown rounding, raises ``ValueError``.
"""
import math
import sys
from decimal import Decimal
from fractions import Fraction
from numbers import Rational
from typing import Literal, Optional, Union, overload

from algebraical import _algebraical

__all__ = ["BigFloat", "Ball", "ROUNDINGS", "Rounding", "add", "sub", "mul", "div", "sqrt", "rounded", "exp", "log",
           "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "gamma", "lgamma", "digamma",
           "erf", "erfc", "pi", "log_two"]

Rounding = Literal["nearest_even", "nearest_away", "toward_zero", "toward_positive", "toward_negative",
                   "away_from_zero"]

#: The roundings: to nearest with ties to even (the default) or away from zero, toward zero, toward +∞, toward −∞,
#: and away from zero.
ROUNDINGS: tuple[Rounding, ...] = ("nearest_even", "nearest_away", "toward_zero", "toward_positive", "toward_negative",
                                   "away_from_zero")

#: A number a BigFloat can be made of.
Number = Union["BigFloat", Rational, int, float, Decimal, str]

_Value = tuple[int, bool, int, int, int]  # (kind, negative, magnitude, exponent, precision); kind 0, 1 or 2
_BallValue = tuple[_Value, _Value]

_DOUBLE = 53
_RADIUS = 32


def _mode(rounding: str) -> int:
    try:
        return ROUNDINGS.index(rounding)
    except ValueError:
        raise ValueError(f"unknown rounding {rounding!r}; one of {', '.join(ROUNDINGS)}") from None


def _dyadic(denominator: int) -> bool:
    return denominator & (denominator - 1) == 0


_MAX_PRECISION = 2 ** 31 - 1


def _checked(precision: Optional[int]) -> Optional[int]:
    """The precision, refused outside [1, 2^31 − 1] as the C++ layer refuses it (some paths do not reach it)."""
    if precision is not None and not 1 <= precision <= _MAX_PRECISION:
        raise ValueError("bigfloat: the precision must be from 1 to 2^31 - 1 bits")
    return precision


def _inexact(x: object) -> Optional[Fraction]:
    """The exact value of a rational or a finite Decimal that no BigFloat holds (its denominator not a power of two),
    to compare exactly; None otherwise."""
    if isinstance(x, Decimal):
        if not x.is_finite():
            return None
        x = Fraction(x)
    if isinstance(x, Rational) and not isinstance(x, int) and not _dyadic(int(x.denominator)):
        return Fraction(x)
    return None


def _value(x: Number, precision: Optional[int], rounding: str) -> _Value:
    """The tuple of a number: exact when no precision is given (a non-dyadic fraction at 53 bits), rounded otherwise."""
    _checked(precision)
    if isinstance(x, BigFloat):
        if precision is None:
            return x._value
        return _algebraical.real_op("round", precision, _mode(rounding), x._value, None)
    if isinstance(x, str):
        return _algebraical.real_from_text(x, _DOUBLE if precision is None else precision, _mode(rounding))
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x) or x == 0:
            kind = 2 if math.isnan(x) else 1 if math.isinf(x) else 0
            return (kind, math.copysign(1.0, x) < 0, 0, 0, _DOUBLE if precision is None else precision)
        return _ratio_value(*x.as_integer_ratio(), precision, rounding)
    if isinstance(x, Decimal):
        if not x.is_finite():
            return _algebraical.real_from_text(str(x), _DOUBLE if precision is None else precision, _mode(rounding))
        if x == 0:
            return (0, x.is_signed(), 0, 0, _DOUBLE if precision is None else precision)
        return _ratio_value(*x.as_integer_ratio(), precision, rounding)
    if isinstance(x, (int, Rational)):
        fraction = Fraction(x)
        return _ratio_value(fraction.numerator, fraction.denominator, precision, rounding)
    raise TypeError(f"expected a number, got {type(x).__name__}")


def _ratio_value(numerator: int, denominator: int, precision: Optional[int], rounding: str) -> _Value:
    if precision is None:
        precision = _DOUBLE
        if _dyadic(denominator):  # exactly, and at least 53 bits: the bits of the numerator's odd part
            odd = abs(numerator)
            if odd:
                odd //= odd & -odd
            precision = max(_DOUBLE, odd.bit_length())
    return _algebraical.real_from_ratio(numerator, denominator, precision, _mode(rounding))


class BigFloat:
    """A binary floating-point number ``±m·2^e`` of a precision of its own, or NaN, ±∞, ±0.

    Args:
        value: An ``int``, ``float``, ``Fraction`` (or other rational), ``Decimal``, decimal text (``"0.1"``,
            ``"-1.5e-7"``, ``"inf"``, ``"nan"``) or BigFloat.
        precision: The precision in bits; by default 53, or more to hold an ``int`` or a dyadic fraction exactly (a
            BigFloat keeps its own).
        rounding: The rounding, one of :data:`ROUNDINGS`, when the value does not fit.
    """

    __slots__ = ("_value",)

    def __init__(self, value: Number = 0, precision: Optional[int] = None,
                 rounding: Rounding = "nearest_even") -> None:
        self._value: _Value = _value(value, precision, rounding)

    @classmethod
    def _of(cls, value: _Value) -> "BigFloat":
        out = cls.__new__(cls)
        out._value = value
        return out

    @property
    def precision(self) -> int:
        """The precision in bits."""
        return self._value[4]

    def is_nan(self) -> bool:
        """Whether it is NaN."""
        return self._value[0] == 2

    def is_infinite(self) -> bool:
        """Whether it is +∞ or −∞."""
        return self._value[0] == 1

    def is_finite(self) -> bool:
        """Whether it is neither NaN nor infinite."""
        return self._value[0] == 0

    def is_zero(self) -> bool:
        """Whether it is +0 or −0."""
        return self._value[0] == 0 and self._value[2] == 0

    def is_negative(self) -> bool:
        """Whether its sign is negative (−0 included)."""
        return self._value[1]

    def as_integer_ratio(self) -> tuple[int, int]:
        """Return the value as a fraction in lowest terms, the denominator positive.

        Raises:
            ValueError: it is NaN.
            OverflowError: it is infinite.
        """
        if self.is_nan():
            raise ValueError("cannot convert NaN to an integer ratio")
        if self.is_infinite():
            raise OverflowError("cannot convert an infinity to an integer ratio")
        return _algebraical.real_to_ratio(self._value)

    def to_string(self, digits: int = 0, rounding: Rounding = "nearest_even") -> str:
        """Return the value in decimal scientific notation, correctly rounded to ``digits`` significant digits (0 for
        enough to read the same value back at its precision): ``-1.25e-7``, ``0``, ``-0``, ``inf``, ``nan``."""
        return _algebraical.real_to_text(self._value, digits, _mode(rounding))

    def __str__(self) -> str:
        return self.to_string()

    def __repr__(self) -> str:
        return f"BigFloat('{self}', precision={self.precision})"

    def __float__(self) -> float:
        return _algebraical.real_to_double(self._value)

    def __int__(self) -> int:
        """Truncated toward zero, without forming the value's denominator (2^(10^9) for a tiny one)."""
        if not self.is_finite():
            self.as_integer_ratio()  # raises ValueError or OverflowError
        _, negative, magnitude, exponent, _ = self._value
        whole = magnitude << exponent if exponent >= 0 else magnitude >> -exponent
        return -whole if negative else whole

    def __bool__(self) -> bool:
        return not self.is_zero()

    def __hash__(self) -> int:
        if self.is_nan():
            return object.__hash__(self)
        if self.is_infinite():
            return hash(-math.inf if self.is_negative() else math.inf)
        # Python's hash of the rational ±m·2^e, modulo the prime 2^61 − 1 (2 invertible), with no 2^|e| formed.
        _, negative, magnitude, exponent, _ = self._value
        modulus = sys.hash_info.modulus
        value = magnitude % modulus * pow(2, exponent, modulus) % modulus
        value = -value if negative else value
        return -2 if value == -1 else value

    def _compare(self, other: object) -> Optional[int]:
        """−1, 0 or 1; 2 when unordered; None for a type it does not compare with."""
        exact = _inexact(other)
        if exact is not None:  # compared exactly, not rounded first
            if not self.is_finite():
                return 2 if self.is_nan() else -1 if self.is_negative() else 1
            mine = Fraction(*self.as_integer_ratio())
            return (mine > exact) - (mine < exact)
        if not isinstance(other, (BigFloat, int, float, Decimal, Rational)):
            return None
        return _algebraical.real_compare(self._value, _value(other, None, "nearest_even"))

    def __eq__(self, other: object) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else order == 0

    def __lt__(self, other: Number) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else order == -1

    def __le__(self, other: Number) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else order in (-1, 0)

    def __gt__(self, other: Number) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else order == 1

    def __ge__(self, other: Number) -> bool:
        order = self._compare(other)
        return NotImplemented if order is None else order in (0, 1)

    def __neg__(self) -> "BigFloat":
        kind, negative, magnitude, exponent, precision = self._value
        return BigFloat._of((kind, not negative, magnitude, exponent, precision))

    def __pos__(self) -> "BigFloat":
        return self

    def __abs__(self) -> "BigFloat":
        kind, _, magnitude, exponent, precision = self._value
        return BigFloat._of((kind, False, magnitude, exponent, precision))

    def _operand(self, other: object) -> Optional["BigFloat"]:
        if isinstance(other, BigFloat):
            return other
        exact = _inexact(other)
        if exact is not None:  # rounded once at this precision
            return BigFloat(exact, self.precision)
        if isinstance(other, (int, float, Decimal, Rational)):
            return BigFloat(other)
        return None

    def _binary(self, name: str, other: object, reflected: bool) -> "BigFloat":
        operand = self._operand(other)
        if operand is None:
            return NotImplemented  # type: ignore[no-any-return]
        precision = max(self.precision, operand.precision) if isinstance(other, BigFloat) else self.precision
        left, right = (operand, self) if reflected else (self, operand)
        return BigFloat._of(_algebraical.real_op(name, precision, 0, left._value, right._value))

    def __add__(self, other: Number) -> "BigFloat":
        return self._binary("add", other, False)

    def __radd__(self, other: Number) -> "BigFloat":
        return self._binary("add", other, True)

    def __sub__(self, other: Number) -> "BigFloat":
        return self._binary("sub", other, False)

    def __rsub__(self, other: Number) -> "BigFloat":
        return self._binary("sub", other, True)

    def __mul__(self, other: Number) -> "BigFloat":
        return self._binary("mul", other, False)

    def __rmul__(self, other: Number) -> "BigFloat":
        return self._binary("mul", other, True)

    def __truediv__(self, other: Number) -> "BigFloat":
        return self._binary("div", other, False)

    def __rtruediv__(self, other: Number) -> "BigFloat":
        return self._binary("div", other, True)


_ZERO_RADIUS: _Value = (0, False, 0, 0, _RADIUS)


class Ball:
    """A midpoint-radius ball ``[m ± r]``: every real within ``r`` of ``m``.

    Args:
        value: The midpoint: a BigFloat as it is, or a number enclosed at ``precision`` bits (exact when it fits,
            otherwise its rounding and the error).
        radius: Added to the radius, rounded upward to 32 bits; nonnegative.
        precision: The midpoint's precision for a number, by default 53.

    Raises:
        ValueError: the radius is negative or NaN.
    """

    __slots__ = ("_value",)

    def __init__(self, value: Union["Ball", Number] = 0, radius: Number = 0, precision: Optional[int] = None) -> None:
        base: _BallValue
        _checked(precision)
        if isinstance(value, str) and not BigFloat(value, _RADIUS).is_finite():
            value = BigFloat(value, precision)  # "nan" or "inf", as repr gives an indeterminate ball
        if isinstance(value, Ball):
            base = value._value
        elif isinstance(value, BigFloat):
            base = (value._value, _ZERO_RADIUS)
        elif isinstance(value, (float, Decimal)) and not math.isfinite(value):
            base = (BigFloat(value)._value, _ZERO_RADIUS)
        else:
            exact = Fraction(value)
            base = _algebraical.ball_from_ratio(exact.numerator, exact.denominator,
                                                _DOUBLE if precision is None else precision)
        extra = BigFloat(radius, _RADIUS, "toward_positive")
        if extra.is_nan() or (extra.is_negative() and not extra.is_zero()):
            raise ValueError("ball: the radius must be nonnegative")
        if not extra.is_zero():
            base = (base[0], _algebraical.real_op("add", _RADIUS, _mode("toward_positive"), base[1], extra._value))
        if base[0][0] != 0 or base[1][0] != 0:  # a midpoint or a radius that is not finite: indeterminate
            base = ((2, False, 0, 0, base[0][4]), (1, False, 0, 0, _RADIUS))
        self._value: _BallValue = base

    @classmethod
    def _of(cls, value: _BallValue) -> "Ball":
        out = cls.__new__(cls)
        out._value = value
        return out

    @classmethod
    def pi(cls, precision: int = _DOUBLE) -> "Ball":
        """Return a ball of π at ``precision`` bits."""
        return cls._of(_algebraical.ball_op("pi", precision, None, None))

    @classmethod
    def log_two(cls, precision: int = _DOUBLE) -> "Ball":
        """Return a ball of ln 2 at ``precision`` bits."""
        return cls._of(_algebraical.ball_op("log_two", precision, None, None))

    @classmethod
    def indeterminate(cls, precision: int = _DOUBLE) -> "Ball":
        """Return the indeterminate ball, ``nan +/- inf``, which holds every value."""
        _checked(precision)
        return cls._of(((2, False, 0, 0, precision), (1, False, 0, 0, _RADIUS)))

    @property
    def midpoint(self) -> BigFloat:
        """The midpoint."""
        return BigFloat._of(self._value[0])

    @property
    def radius(self) -> BigFloat:
        """The radius, an upper bound of the distance from the midpoint, of 32 bits."""
        return BigFloat._of(self._value[1])

    @property
    def precision(self) -> int:
        """The midpoint's precision."""
        return self._value[0][4]

    def is_exact(self) -> bool:
        """Whether the radius is 0."""
        return self.radius.is_zero()

    def is_finite(self) -> bool:
        """Whether the ball encloses its values (its midpoint is finite); False when indeterminate."""
        return self.midpoint.is_finite()

    def lower(self, precision: Optional[int] = None) -> BigFloat:
        """Return a lower bound of the ball, rounded downward (at the ball's precision by default)."""
        p = self.precision if precision is None else precision
        return BigFloat._of(_algebraical.real_op("sub", p, _mode("toward_negative"), self._value[0], self._value[1]))

    def upper(self, precision: Optional[int] = None) -> BigFloat:
        """Return an upper bound of the ball, rounded upward (at the ball's precision by default)."""
        p = self.precision if precision is None else precision
        return BigFloat._of(_algebraical.real_op("add", p, _mode("toward_positive"), self._value[0], self._value[1]))

    def contains(self, x: Union["Ball", Number]) -> bool:
        """Return whether the ball holds a value or another ball, exactly."""
        if isinstance(x, Ball):
            return _algebraical.ball_relation("contains_ball", self._value, x._value)
        exact = _inexact(x)
        if exact is not None:
            if not self.is_finite():
                return True
            middle = Fraction(*self.midpoint.as_integer_ratio())
            return abs(exact - middle) <= Fraction(*self.radius.as_integer_ratio())
        return _algebraical.ball_relation("contains", self._value, _value(x, None, "nearest_even"))

    def overlaps(self, other: "Ball") -> bool:
        """Return whether two balls share a value, exactly."""
        return _algebraical.ball_relation("overlaps", self._value, other._value)

    def __str__(self) -> str:
        return f"{self.midpoint} +/- {self.radius.to_string(3, 'toward_positive')}"

    def __repr__(self) -> str:
        return f"Ball('{self.midpoint}', '{self.radius.to_string(3, 'toward_positive')}', precision={self.precision})"

    def __neg__(self) -> "Ball":
        return Ball._of(((-self.midpoint)._value, self._value[1]))

    def __pos__(self) -> "Ball":
        return self

    def _binary(self, name: str, other: object, reflected: bool) -> "Ball":
        if isinstance(other, Ball):
            operand, precision = other, max(self.precision, other.precision)
        elif isinstance(other, (BigFloat, int, float, Decimal, Rational)):
            operand, precision = Ball(other, precision=self.precision), self.precision
        else:
            return NotImplemented  # type: ignore[no-any-return]
        left, right = (operand, self) if reflected else (self, operand)
        return Ball._of(_algebraical.ball_op(name, precision, left._value, right._value))

    def __add__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("add", other, False)

    def __radd__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("add", other, True)

    def __sub__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("sub", other, False)

    def __rsub__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("sub", other, True)

    def __mul__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("mul", other, False)

    def __rmul__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("mul", other, True)

    def __truediv__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("div", other, False)

    def __rtruediv__(self, other: Union["Ball", Number]) -> "Ball":
        return self._binary("div", other, True)


def _as_bigfloat(x: Number, precision: Optional[int]) -> BigFloat:
    if isinstance(x, BigFloat):
        return x
    exact = _inexact(x)
    if exact is not None:
        return BigFloat(exact, _DOUBLE if precision is None else precision)
    if isinstance(x, str):
        return BigFloat(x, precision)
    return BigFloat(x)


def _binary(name: str, x: Number, y: Number, precision: Optional[int], rounding: Rounding) -> BigFloat:
    a, b = _as_bigfloat(x, precision), _as_bigfloat(y, precision)
    p = max(a.precision, b.precision) if precision is None else precision
    return BigFloat._of(_algebraical.real_op(name, p, _mode(rounding), a._value, b._value))


def add(x: Number, y: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ``x + y`` correctly rounded (to the larger precision of the operands by default)."""
    return _binary("add", x, y, precision, rounding)


def sub(x: Number, y: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ``x − y`` correctly rounded."""
    return _binary("sub", x, y, precision, rounding)


def mul(x: Number, y: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ``x · y`` correctly rounded."""
    return _binary("mul", x, y, precision, rounding)


def div(x: Number, y: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ``x / y`` correctly rounded (±∞ for a nonzero ``x`` over ±0, NaN for 0/0)."""
    return _binary("div", x, y, precision, rounding)


def rounded(x: Number, precision: int, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ``x`` rounded to ``precision`` bits, once (a fraction such as 1/3 in the rounding asked)."""
    return BigFloat(x, precision, rounding)


def _unary(name: str, x: Union[Ball, Number], precision: Optional[int], rounding: Rounding) -> Union[Ball, BigFloat]:
    _mode(rounding)  # refused even where a ball does not use it
    if isinstance(x, Ball):
        return Ball._of(_algebraical.ball_op(name, x.precision if precision is None else precision, x._value, None))
    a = _as_bigfloat(x, precision)
    return BigFloat._of(_algebraical.real_op(name, a.precision if precision is None else precision, _mode(rounding),
                                             a._value, None))


@overload
def sqrt(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def sqrt(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def sqrt(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the square root, correctly rounded (NaN below 0), or a ball of it."""
    return _unary("sqrt", x, precision, rounding)


@overload
def exp(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def exp(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def exp(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return ``e^x``, correctly rounded, or a ball of it."""
    return _unary("exp", x, precision, rounding)


@overload
def log(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def log(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def log(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the natural logarithm, correctly rounded (NaN below 0, −∞ at 0), or a ball of it."""
    return _unary("log", x, precision, rounding)


@overload
def sin(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def sin(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def sin(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the sine, correctly rounded, or a ball of it."""
    return _unary("sin", x, precision, rounding)


@overload
def cos(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def cos(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def cos(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the cosine, correctly rounded, or a ball of it."""
    return _unary("cos", x, precision, rounding)


@overload
def tan(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def tan(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def tan(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the tangent, correctly rounded, or a ball of it."""
    return _unary("tan", x, precision, rounding)


@overload
def asin(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def asin(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def asin(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the arcsine, correctly rounded (NaN outside [−1, 1]), or a ball of it."""
    return _unary("asin", x, precision, rounding)


@overload
def acos(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def acos(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def acos(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the arccosine, correctly rounded (NaN outside [−1, 1]), or a ball of it."""
    return _unary("acos", x, precision, rounding)


@overload
def atan(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def atan(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def atan(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the arctangent, correctly rounded, or a ball of it."""
    return _unary("atan", x, precision, rounding)


@overload
def sinh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def sinh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def sinh(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the hyperbolic sine, correctly rounded, or a ball of it."""
    return _unary("sinh", x, precision, rounding)


@overload
def cosh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def cosh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def cosh(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the hyperbolic cosine, correctly rounded, or a ball of it."""
    return _unary("cosh", x, precision, rounding)


@overload
def tanh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def tanh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def tanh(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the hyperbolic tangent, correctly rounded, or a ball of it."""
    return _unary("tanh", x, precision, rounding)


@overload
def asinh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def asinh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def asinh(x: Union[Ball, Number], precision: Optional[int] = None,
          rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the inverse hyperbolic sine, correctly rounded, or a ball of it (``OverflowError`` for |x| ≥ 2^(2^61),
    the range's last binade)."""
    return _unary("asinh", x, precision, rounding)


@overload
def acosh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def acosh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def acosh(x: Union[Ball, Number], precision: Optional[int] = None,
          rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the inverse hyperbolic cosine, correctly rounded (NaN below 1), or a ball of it (``OverflowError`` for
    x ≥ 2^(2^61), the range's last binade)."""
    return _unary("acosh", x, precision, rounding)


@overload
def atanh(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def atanh(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def atanh(x: Union[Ball, Number], precision: Optional[int] = None,
          rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the inverse hyperbolic tangent, correctly rounded (NaN outside [−1, 1], ±∞ at ±1), or a ball of it."""
    return _unary("atanh", x, precision, rounding)


@overload
def gamma(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def gamma(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def gamma(x: Union[Ball, Number], precision: Optional[int] = None,
          rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the gamma function, correctly rounded ((n − 1)! at an integer n > 0, NaN at its poles 0, −1, −2, … but
    ±∞ at ±0), or a ball of it (indeterminate when it meets a pole)."""
    return _unary("gamma", x, precision, rounding)


@overload
def lgamma(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def lgamma(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def lgamma(x: Union[Ball, Number], precision: Optional[int] = None,
           rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return ln |Γ(x)|, correctly rounded (+∞ at ±∞ and at the poles 0, −1, −2, …, +0 at 1 and 2), or a ball of it
    (indeterminate when it meets a pole). ``OverflowError`` for |x| ≥ 2^(2^60 + 1), where Stirling's series squares
    its argument past the exponents' range."""
    return _unary("lgamma", x, precision, rounding)


@overload
def digamma(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def digamma(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def digamma(x: Union[Ball, Number], precision: Optional[int] = None,
            rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the digamma function ψ(x) = Γ'(x)/Γ(x), correctly rounded (NaN at −∞ and the negative integers, ∓∞ at
    ±0), or a ball of it (indeterminate when it meets a pole). ``OverflowError`` for |x| ≥ 2^(2^60 − 1), where
    Stirling's series squares its argument past the exponents' range."""
    return _unary("digamma", x, precision, rounding)


@overload
def erf(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def erf(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def erf(x: Union[Ball, Number], precision: Optional[int] = None,
        rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the error function, correctly rounded, or a ball of it."""
    return _unary("erf", x, precision, rounding)


@overload
def erfc(x: Ball, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> Ball: ...
@overload
def erfc(x: Number, precision: Optional[int] = None, rounding: Rounding = "nearest_even") -> BigFloat: ...
def erfc(x: Union[Ball, Number], precision: Optional[int] = None,
         rounding: Rounding = "nearest_even") -> Union[Ball, BigFloat]:
    """Return the complementary error function 1 − erf(x), correctly rounded without the difference's cancellation,
    or a ball of it."""
    return _unary("erfc", x, precision, rounding)


def pi(precision: int = _DOUBLE, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return π correctly rounded to ``precision`` bits."""
    return BigFloat._of(_algebraical.real_op("pi", precision, _mode(rounding), None, None))


def log_two(precision: int = _DOUBLE, rounding: Rounding = "nearest_even") -> BigFloat:
    """Return ln 2 correctly rounded to ``precision`` bits."""
    return BigFloat._of(_algebraical.real_op("log_two", precision, _mode(rounding), None, None))
