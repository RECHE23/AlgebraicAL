"""Exact linear algebra: products, determinants, ranks, reduced row echelon forms, kernels, inverses and solutions of
linear systems, characteristic polynomials; over the integers, the Hermite and Smith normal forms and the LLL
reduction of lattice bases, exact or with a floating-point pass.

A matrix is a sequence of its rows, each a sequence of entries, all of one length (``[[1, 2], [3, 4]]``; ``[]`` is the
0 × 0 matrix). The ring follows from the arguments, as in :mod:`algebraical.poly`:

* ``modulus=n`` — the residues modulo ``n`` (``GF(p)`` modulo a prime): entries are ``int``, results are ``int`` in
  ``[0, n)``; elimination needs each pivot met to be a unit, always true modulo a prime;
* otherwise, the rationals when an entry is not an integer or the function needs a field (elimination, kernels,
  inverses, solutions), results ``Fraction``; else the integers, results ``int``.

    from algebraical import matrix
    matrix.det([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])      # 4, by Bareiss's fraction-free elimination
    matrix.inverse([[2, 1], [1, 3]])                       # [[Fraction(3, 5), Fraction(-1, 5)], [...]]
    matrix.kernel([[1, 2, 3], [4, 5, 6]])                  # [[Fraction(1, 1), Fraction(-2, 1), Fraction(1, 1)]]
    matrix.det([[1, 2], [3, 4]], modulus=7)                # 5
    matrix.lll([[1, 0, 0, 1345], [0, 1, 0, 35], [0, 0, 1, 154]])   # [[0, 9, -2, 7], [1, 1, -9, -6], [1, -3, -8, 8]]

Rows of different lengths, or shapes that do not fit, raise ``ValueError``; so does a singular matrix where a regular
one is needed, and a pivot that is not a unit modulo a composite.
"""
import operator
from collections.abc import Iterable
from decimal import Decimal
from fractions import Fraction
from numbers import Rational
from typing import Any, Optional, SupportsIndex, Union

from algebraical import _algebraical

Entry = Union[Rational, int, float, Decimal, str]
Rows = Iterable[Iterable[Entry]]
Matrix = list[list[Any]]  # list[list[int]] over the integers and the residues, list[list[Fraction]] over the rationals

__all__ = ["mul", "det", "rank", "rref", "kernel", "inverse", "solve", "charpoly", "hermite", "hermite_with_transform", "smith",
           "lll", "lll_with_transform", "lll_floating", "lll_floating_with_transform"]

_INTEGERS, _RATIONALS, _RESIDUES = 0, 1, 2


def _fraction(c: Entry) -> Fraction:
    return c if isinstance(c, Fraction) else Fraction(c)


def _exact(c: Entry) -> Union[int, Fraction]:
    """An int as it is, which has a numerator and a denominator of its own; any other value as a Fraction."""
    return c if isinstance(c, int) else _fraction(c)


class _Ring:
    """The ring of a call, its matrices in the engine's form, and the conversion of its results."""

    def __init__(self, matrices: tuple[Rows, ...], modulus: Optional[SupportsIndex], field: bool = False):
        if modulus is not None:
            self.kind, self.modulus = _RESIDUES, operator.index(modulus)
            self.inputs: list[list[list[Any]]] = [[[operator.index(c) for c in row] for row in a]  # type: ignore[arg-type]
                                                  for a in matrices]
            return
        values = [[[_exact(c) for c in row] for row in a] for a in matrices]
        rational = field or any(c.denominator != 1 for a in values for row in a for c in row)
        self.modulus = 0
        if rational:
            self.kind = _RATIONALS
            self.inputs = [[[(c.numerator, c.denominator) for c in row] for row in a] for a in values]
        else:
            self.kind = _INTEGERS
            self.inputs = [[[c.numerator for c in row] for row in a] for a in values]

    def value(self, c: Any) -> Any:
        return Fraction(*c) if self.kind == _RATIONALS else c

    def matrix(self, rows: list[list[Any]]) -> Matrix:
        return [[self.value(c) for c in row] for row in rows]


def mul(a: Rows, b: Rows, modulus: Optional[SupportsIndex] = None) -> Matrix:
    """Return the product ``a · b``.

    Raises:
        ValueError: ``a``'s column count is not ``b``'s row count.
    """
    ring = _Ring((a, b), modulus)
    return ring.matrix(_algebraical.mat_mul(ring.kind, ring.modulus, *ring.inputs))


def det(a: Rows, modulus: Optional[SupportsIndex] = None) -> Any:
    """Return the determinant of a square matrix (1 for 0 × 0): over the integers by Bareiss's fraction-free
    elimination, every intermediate entry a minor, and from order 16 by the multimodular method (exact: modulo
    word-sized primes up to Hadamard's bound, joined by the CRT); over a field by Gaussian elimination.

    Raises:
        ValueError: ``a`` is not square, or a pivot is not a unit modulo ``modulus``.
    """
    ring = _Ring((a,), modulus)
    return ring.value(_algebraical.mat_det(ring.kind, ring.modulus, *ring.inputs))


def rank(a: Rows, modulus: Optional[SupportsIndex] = None) -> int:
    """Return the rank (over the integers, that over the rationals).

    Raises:
        ValueError: a pivot is not a unit modulo ``modulus``.
    """
    ring = _Ring((a,), modulus)
    return int(_algebraical.mat_rank(ring.kind, ring.modulus, *ring.inputs))


def rref(a: Rows, modulus: Optional[SupportsIndex] = None) -> tuple[Matrix, list[int]]:
    """Return the reduced row echelon form and its pivot columns ``(form, pivots)``: each pivot 1 and alone in its
    column, the zero rows last; ``len(pivots)`` is the rank.

    Raises:
        ValueError: a pivot is not a unit modulo ``modulus``.
    """
    ring = _Ring((a,), modulus, field=True)
    form, pivots = _algebraical.mat_rref(ring.kind, ring.modulus, *ring.inputs)
    return ring.matrix(form), list(pivots)


def kernel(a: Rows, modulus: Optional[SupportsIndex] = None) -> Matrix:
    """Return a basis of the kernel ``{x : a · x = 0}`` as a list of vectors, one per column without a pivot: 1 at
    that column, 0 at the other free columns.

    Raises:
        ValueError: a pivot is not a unit modulo ``modulus``.
    """
    ring = _Ring((a,), modulus, field=True)
    columns = ring.matrix(_algebraical.mat_kernel(ring.kind, ring.modulus, *ring.inputs))
    return [list(vector) for vector in zip(*columns)]


def inverse(a: Rows, modulus: Optional[SupportsIndex] = None) -> Matrix:
    """Return the inverse of a regular square matrix.

    Raises:
        ValueError: ``a`` is not square or is singular, or a pivot is not a unit modulo ``modulus``.
    """
    ring = _Ring((a,), modulus, field=True)
    return ring.matrix(_algebraical.mat_solve(ring.kind, ring.modulus, ring.inputs[0], None))


def solve(a: Rows, b: Union[Rows, Iterable[Entry]], modulus: Optional[SupportsIndex] = None) -> Any:
    """Return ``x`` with ``a · x = b`` for a regular square ``a``: a vector when ``b`` is one (a sequence of entries),
    otherwise a matrix of ``b``'s column count.

    Raises:
        ValueError: ``a`` is not square or is singular, ``b``'s row count is not ``a``'s, or a pivot is not a unit
            modulo ``modulus``.
    """
    rows = list(b)
    vector = all(not isinstance(r, Iterable) or isinstance(r, str) for r in rows)
    right = [[r] for r in rows] if vector else rows
    ring = _Ring((a, right), modulus, field=True)  # type: ignore[arg-type]
    out = ring.matrix(_algebraical.mat_solve(ring.kind, ring.modulus, *ring.inputs))
    return [row[0] for row in out] if vector else out


def charpoly(a: Rows, modulus: Optional[SupportsIndex] = None) -> list[Any]:
    """Return the characteristic polynomial ``det(x·I − a)`` of a square matrix, its coefficients from the constant up
    as in :mod:`algebraical.poly` (monic of degree ``n``; ``[1]`` for 0 × 0): over the integers and the rationals by
    the multimodular method from order 12 (Hessenberg's form modulo word-sized primes, joined by the Chinese remainder
    theorem; over the rationals on the matrix with its denominators cleared), otherwise and modulo any ``modulus`` by
    Berkowitz's algorithm, which divides nowhere.

    Raises:
        ValueError: ``a`` is not square.
    """
    ring = _Ring((a,), modulus)
    return [ring.value(c) for c in _algebraical.mat_charpoly(ring.kind, ring.modulus, *ring.inputs)]


def _integers(a: Iterable[Iterable[SupportsIndex]]) -> list[list[int]]:
    return [[operator.index(c) for c in row] for row in a]


def hermite(a: Iterable[Iterable[SupportsIndex]]) -> list[list[int]]:
    """Return the Hermite normal form of an integer matrix, the row echelon form of its row lattice: each pivot
    positive, the entries above it in ``[0, pivot)``, the zero rows last. Two matrices have one row lattice exactly
    when their forms are equal."""
    return _algebraical.mat_hermite(_integers(a), False)  # type: ignore[no-any-return]


def hermite_with_transform(a: Iterable[Iterable[SupportsIndex]]) -> tuple[list[list[int]], list[list[int]]]:
    """Return ``(h, u)``: the Hermite normal form and a unimodular ``u`` with ``u · a = h``."""
    return _algebraical.mat_hermite(_integers(a), True)  # type: ignore[no-any-return]


def smith(a: Iterable[Iterable[SupportsIndex]]) -> list[list[int]]:
    """Return the Smith normal form of an integer matrix: diagonal, ``d_1 | d_2 | …`` nonnegative (the invariant
    factors, then zeros)."""
    return _algebraical.mat_smith(_integers(a))


def _delta(delta: Entry) -> Fraction:
    return _fraction(delta)


def lll(a: Iterable[Iterable[SupportsIndex]], delta: Entry = Fraction(3, 4)) -> list[list[int]]:
    """Return the LLL-reduced basis of the lattice spanned by the rows of ``a`` (exact integer arithmetic, Cohen's
    algorithm 2.6.7): size-reduced and satisfying Lovász's condition with ``delta``.

    Raises:
        ValueError: the rows are linearly dependent, or ``delta`` is not in ``(1/4, 1)``.
    """
    d = _delta(delta)
    return _algebraical.mat_lll(_integers(a), d.numerator, d.denominator, False, False)  # type: ignore[no-any-return]


def lll_with_transform(a: Iterable[Iterable[SupportsIndex]],
                       delta: Entry = Fraction(3, 4)) -> tuple[list[list[int]], list[list[int]]]:
    """Return ``(b, u)``: the LLL-reduced basis and the unimodular ``u`` with ``u · a = b``.

    Raises:
        ValueError: the rows are linearly dependent, or ``delta`` is not in ``(1/4, 1)``.
    """
    d = _delta(delta)
    return _algebraical.mat_lll(_integers(a), d.numerator, d.denominator, True, False)  # type: ignore[no-any-return]


def lll_floating(a: Iterable[Iterable[SupportsIndex]], delta: Entry = Fraction(3, 4)) -> list[list[int]]:
    """Return an LLL-reduced basis of the lattice spanned by the rows of ``a``, with the guarantees of :func:`lll`
    (size-reduced and satisfying Lovász's condition with ``delta``, checked exactly) but not necessarily its basis: a
    floating-point pass (Nguyen and Stehlé's L², in 63-bit software floats) does most of the work, then the exact
    reduction completes it. Much faster on large entries, and the same result on every platform.

    Raises:
        ValueError: the rows are linearly dependent, or ``delta`` is not in ``(1/4, 1)``.
    """
    d = _delta(delta)
    return _algebraical.mat_lll(_integers(a), d.numerator, d.denominator, False, True)  # type: ignore[no-any-return]


def lll_floating_with_transform(a: Iterable[Iterable[SupportsIndex]],
                                delta: Entry = Fraction(3, 4)) -> tuple[list[list[int]], list[list[int]]]:
    """Return ``(b, u)``: the basis of :func:`lll_floating` and the unimodular ``u`` with ``u · a = b``.

    Raises:
        ValueError: the rows are linearly dependent, or ``delta`` is not in ``(1/4, 1)``.
    """
    d = _delta(delta)
    return _algebraical.mat_lll(_integers(a), d.numerator, d.denominator, True, True)  # type: ignore[no-any-return]
