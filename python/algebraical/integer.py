"""Integer functions beyond Python's ``math``: integer roots of any degree, the square root with its remainder,
perfect squares, the extended GCD. They take any ``int`` (or object with ``__index__``) and return ``int``."""
from typing import SupportsIndex

from algebraical import _algebraical

__all__ = ["iroot", "isqrt_rem", "is_perfect_square", "gcdext"]


def iroot(n: SupportsIndex, k: SupportsIndex) -> int:
    """Return the ``k``-th root of ``n`` truncated toward zero; a negative ``n`` needs an odd ``k``.

    Raises:
        ValueError: ``k`` is 0, or ``n`` is negative and ``k`` even.
    """
    return _algebraical.iroot(n, k)


def isqrt_rem(n: SupportsIndex) -> tuple[int, int]:
    """Return ``(s, r)`` with ``s = isqrt(n)`` and ``r = n - s*s``.

    Raises:
        ValueError: ``n`` is negative.
    """
    return _algebraical.isqrt_rem(n)


def is_perfect_square(n: SupportsIndex) -> bool:
    """Return whether ``n`` is the square of an integer (False for a negative ``n``)."""
    return _algebraical.is_perfect_square(n)


def gcdext(a: SupportsIndex, b: SupportsIndex) -> tuple[int, int, int]:
    """Return ``(g, s, t)`` with ``g = gcd(a, b) = s*a + t*b``, the smallest such coefficients (as GMP's)."""
    return _algebraical.gcdext(a, b)
