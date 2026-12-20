"""Number theory on Python's ``int``: primality (Miller–Rabin with a deterministic set of bases below 2**64,
Baillie–PSW above), the primes, factorisation (trial division, perfect powers, Pollard–Brent), the arithmetic
functions, the Jacobi and Kronecker symbols, square roots modulo a prime and the Chinese remainder theorem.

``factor`` is quick while the second-largest prime factor stays below about 2**50 and slow past it (the
elliptic-curve method is to come); it runs without the GIL, so other threads keep going meanwhile.
"""
from collections.abc import Iterable
from typing import Optional, SupportsIndex

from algebraical import _algebraical

__all__ = ["is_prime", "next_prime", "prev_prime", "primes_up_to", "jacobi", "kronecker", "factor", "perfect_power",
           "totient", "moebius", "divisors", "sqrt_mod", "crt"]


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
