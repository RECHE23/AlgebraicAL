"""Number theory on Python's ``int``: primality (Miller–Rabin with a deterministic set of bases below 2**64,
Baillie–PSW above), the primes, factorisation (trial division, perfect powers, Pollard–Brent on one limb, the
self-initialising quadratic sieve up to 290 bits with an elliptic-curve pretest, and ECM alone past it), the
arithmetic functions, the Jacobi and Kronecker symbols, square roots modulo a prime, the Chinese remainder theorem,
and the multiplicative group modulo ``n``: orders, primitive roots and discrete logarithms.

``factor`` takes about 0.17 s on a balanced composite of 41 digits and 9 s at 65 digits by the quadratic sieve, and
about 0.1 s for a factor of 15 digits, 1.5 s for 20 and 10 s for 25 by ECM. The orders, primitive roots and logarithms
factor ``n`` and the ``p − 1`` of its primes; a logarithm takes the square root of the largest prime of the base's
order in time. All run without the GIL, so other threads keep going meanwhile.
"""
from collections.abc import Iterable
from typing import Optional, SupportsIndex

from algebraical import _algebraical

__all__ = ["is_prime", "next_prime", "prev_prime", "primes_up_to", "jacobi", "kronecker", "factor", "perfect_power",
           "totient", "moebius", "divisors", "sqrt_mod", "crt", "multiplicative_order", "is_primitive_root",
           "primitive_root", "discrete_log"]


def is_prime(n: SupportsIndex) -> bool:
    """Return whether ``n`` is prime: exactly below 2**64, by Baillie–PSW above (no counterexample is known)."""
    return _algebraical.is_prime(n)


def next_prime(n: SupportsIndex) -> int:
    """Return the smallest prime above ``n``."""
    return _algebraical.next_prime(n)


def prev_prime(n: SupportsIndex) -> int:
    """Return the largest prime below ``n``.

    Raises:
        ValueError: ``n <= 2``.
    """
    return _algebraical.prev_prime(n)


def primes_up_to(n: int) -> list[int]:
    """Return the primes up to ``n`` (included), ascending, by the sieve of Eratosthenes."""
    if n < 0:
        return []
    return _algebraical.primes_up_to(n)


def jacobi(a: SupportsIndex, n: SupportsIndex) -> int:
    """Return the Jacobi symbol ``(a / n)``, -1, 0 or 1.

    Raises:
        ValueError: ``n`` is not odd and positive.
    """
    return _algebraical.jacobi(a, n)


def kronecker(a: SupportsIndex, n: SupportsIndex) -> int:
    """Return the Kronecker symbol ``(a / n)``, Jacobi's extended to every ``n``."""
    return _algebraical.kronecker(a, n)


def factor(n: SupportsIndex) -> dict[int, int]:
    """Return the factorisation of ``n`` as ``{prime: exponent}``, ascending (empty for 1; as SymPy's ``factorint``).

    Raises:
        ValueError: ``n`` is not positive.
    """
    return dict(_algebraical.factor(n))


def perfect_power(n: SupportsIndex) -> tuple[int, int]:
    """Return ``(base, exponent)`` with ``base**exponent == n`` and the exponent largest (``(n, 1)`` when ``n`` is no
    perfect power).

    Raises:
        ValueError: ``n < 2``.
    """
    return _algebraical.perfect_power(n)


def totient(n: SupportsIndex) -> int:
    """Return Euler's totient of ``n``, the count of the integers in ``[1, n]`` coprime to it.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.totient(n)


def moebius(n: SupportsIndex) -> int:
    """Return the Möbius function of ``n``: 0 when a square above 1 divides it, else ``(-1)**k`` for ``k`` primes.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.moebius(n)


def divisors(n: SupportsIndex) -> list[int]:
    """Return the positive divisors of ``n``, ascending.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.divisors(n)


def sqrt_mod(a: SupportsIndex, p: SupportsIndex) -> Optional[int]:
    """Return the smaller square root of ``a`` modulo the prime ``p``, or ``None`` when ``a`` is no square modulo ``p``.

    Raises:
        ValueError: ``p`` is not prime.
    """
    return _algebraical.sqrt_mod(a, p)


def crt(residues: Iterable[SupportsIndex], moduli: Iterable[SupportsIndex]) -> Optional[tuple[int, int]]:
    """Return ``(r, m)``: the ``x ≡ r (mod m)`` equivalent to every ``x ≡ residues[i] (mod moduli[i])``, ``m`` the LCM
    of the moduli (coprime or not), or ``None`` when the congruences contradict each other.

    Raises:
        ValueError: the lists differ in length, or a modulus is not positive.
    """
    residues, moduli = list(residues), list(moduli)
    if len(residues) != len(moduli):
        raise ValueError("crt: as many residues as moduli are needed")
    return _algebraical.crt(list(zip(residues, moduli)))


def multiplicative_order(a: SupportsIndex, n: SupportsIndex) -> int:
    """Return the multiplicative order of ``a`` modulo ``n``: the least ``k > 0`` with ``a**k ≡ 1 (mod n)``; 1 modulo 1.

    Raises:
        ValueError: ``n`` is not positive, or ``a`` shares a factor with it.
    """
    return _algebraical.multiplicative_order(a, n)


def is_primitive_root(a: SupportsIndex, n: SupportsIndex) -> bool:
    """Return whether ``a`` is a primitive root modulo ``n``: coprime to ``n``, of order ``totient(n)``.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.is_primitive_root(a, n)


def primitive_root(n: SupportsIndex) -> Optional[int]:
    """Return the least primitive root modulo ``n`` (0 modulo 1), or ``None`` when there is none: one exists exactly
    for 1, 2, 4, ``p**k`` and ``2 * p**k``, ``p`` an odd prime.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.primitive_root(n)


def discrete_log(a: SupportsIndex, base: SupportsIndex, n: SupportsIndex) -> Optional[int]:
    """Return the least ``x >= 0`` with ``base**x ≡ a (mod n)``, for any modulus and any base (coprime to ``n`` or
    not), or ``None`` when there is none. SymPy's ``discrete_log(n, a, base)`` takes the modulus first.

    Raises:
        ValueError: ``n`` is not positive.
    """
    return _algebraical.discrete_log(a, base, n)
