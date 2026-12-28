r"""AlgebraicAL — exact and algebraic computation, exposed to Python.

AlgebraicAL is a header-only C++20 library whose every algorithm also runs during compilation: arbitrary-precision
integers and rationals, number theory, finite fields, polynomials, exact linear algebra and correctly rounded
multiprecision floats, and real algebraic numbers. This package carries the headers (:func:`get_include`) and the
compiled extension, ``algebraical._algebraical``, under eight modules that take and return Python's own ``int`` and
``fractions.Fraction`` (and, for the last two, numbers of their own):

* :mod:`algebraical.integer` — integer roots, the extended GCD, perfect squares;
* :mod:`algebraical.rational` — continued fractions, convergents, best approximations, simplest rationals;
* :mod:`algebraical.ntheory` — primality, the primes, factorisation, the arithmetic functions, modular square roots,
  the Chinese remainder theorem;
* :mod:`algebraical.poly` — polynomials over the integers, the rationals and the residues: products, division, GCDs,
  resultants, factorisation and roots;
* :mod:`algebraical.mpoly` — sparse polynomials in several variables over the same rings, as ``dict`` from exponent
  tuples to coefficients: products, exact quotients, GCDs, Gröbner bases and normal forms, powers, derivatives,
  evaluation and text;
* :mod:`algebraical.matrix` — matrices over the same rings: determinants (Bareiss), ranks, reduced row echelon
  forms, kernels, inverses, linear systems and characteristic polynomials; over the integers, Hermite and Smith
  normal forms and LLL reduction;
* :mod:`algebraical.real` — :class:`~algebraical.real.BigFloat`, binary floats of any precision correctly rounded in
  six modes, with the elementary functions, and :class:`~algebraical.real.Ball`, midpoint-radius balls that carry a
  proven error bound;
* :mod:`algebraical.algebraic` — :class:`~algebraical.algebraic.RealAlgebraic`, exact real algebraic numbers: the real
  roots of polynomials, compared exactly, with the four operations.

    import algebraical
    algebraical.ntheory.factor(2**64 + 1)        # {274177: 1, 67280421310721: 1}
    algebraical.rational.limit_denominator(3.141592653589793, 1000)   # Fraction(355, 113)

A division by zero raises ``ZeroDivisionError``; another value outside a function's domain raises ``ValueError``; a
result too large to hold raises ``OverflowError``; a failure inside the extension raises :class:`error`. An
integer or polynomial factorisation, a discrete logarithm, a lattice reduction, the real or complex roots of a
polynomial, a GCD, Gröbner basis or normal form in several variables that runs long stops at Ctrl-C with
``KeyboardInterrupt``.
"""
import os as _os
import types as _types
import typing as _typing

from algebraical import _algebraical
from algebraical._algebraical import error

__all__ = ["error", "get_include", "__version__", "integer", "rational", "ntheory", "poly", "mpoly", "matrix", "real",
           "algebraic"]

__version__ = "2026.12.22"

if _algebraical.version() != __version__:  # pragma: no cover - a stale in-place build
    raise ImportError(f"algebraical: the extension was built as {_algebraical.version()}, the package is "
                      f"{__version__}: rebuild it (make python)")

_SUBMODULES = ("integer", "rational", "ntheory", "poly", "mpoly", "matrix", "real", "algebraic")

if _typing.TYPE_CHECKING:  # the type checker sees the submodules themselves, and no catch-all attribute
    from algebraical import algebraic, integer, matrix, mpoly, ntheory, poly, rational, real  # noqa: F401
else:
    def __getattr__(name: str) -> _types.ModuleType:
        """Loads algebraical.integer, algebraical.rational, algebraical.ntheory, algebraical.poly,
        algebraical.mpoly, algebraical.matrix, algebraical.real and algebraical.algebraic on first use."""
        if name in _SUBMODULES:
            import importlib  # pylint: disable=import-outside-toplevel

            return importlib.import_module(f"algebraical.{name}")
        raise AttributeError(f"module 'algebraical' has no attribute {name!r}")


def get_include() -> str:
    """Return the directory to add to a C++ include path for AlgebraicAL's headers.

    ``#include <algebraical/algebraical.hpp>`` resolves against it. AlgebraicAL is header-only and shipped inside the
    installed package, so a project can compile against it located through its Python install.

    Returns:
        str: The absolute path of AlgebraicAL's include directory.
    """
    here = _os.path.dirname(_os.path.abspath(__file__))
    packaged = _os.path.join(here, "include")
    if _os.path.isdir(_os.path.join(packaged, "algebraical")):
        return packaged
    return _os.path.normpath(_os.path.join(here, _os.pardir, _os.pardir, "include"))
