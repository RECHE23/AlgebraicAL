/*!
 * \file algebraical/core/config.hpp
 * \brief The compilation modes AlgebraicAL refuses, checked by every header through the core.
 *
 *        `-ffast-math` (GCC, Clang), `-ffinite-math-only` and `/fp:fast` (MSVC) let the compiler reassociate and
 *        contract `double` operations and assume no infinity or NaN: a bound of an enclosure could then fall on the
 *        wrong side of its value, a conversion from a `double` read the wrong bits, a test of `NaN` vanish. The
 *        library refuses to compile under them rather than give answers it cannot vouch for. Under GCC it refuses too
 *        the parts of `-ffast-math` that GCC's macros reveal: `-funsafe-math-optimizations`, `-fassociative-math`,
 *        `-freciprocal-math`, `-fno-signed-zeros`, and so `-ffast-math -fno-finite-math-only`.
 *
 *        Not caught, for no macro reveals them, and not supported: under Clang, those same parts; under either
 *        compiler, a program linked with `-ffast-math`, which sets the processor's flush-to-zero mode at start-up,
 *        while the translation units that include AlgebraicAL were compiled without it.
 *
 *        It refuses a standard older than C++20 too, so that every header, since each reaches the core, gives that
 *        one message first when included alone, before the errors of the C++20 code. Free of includes, so that any
 *        core header may include it first.
 */
#ifndef ALGEBRAICAL_CORE_CONFIG_HPP
#define ALGEBRAICAL_CORE_CONFIG_HPP

// _MSVC_LANG first: MSVC leaves __cplusplus at 199711L without /Zc:__cplusplus.
#if defined(_MSVC_LANG)
#if _MSVC_LANG < 202002L
#error "AlgebraicAL needs C++20 or later (/std:c++20)"
#endif
#elif __cplusplus < 202002L
#error "AlgebraicAL needs C++20 or later (-std=c++20)"
#endif

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0) || defined(_M_FP_FAST)
#error "AlgebraicAL needs IEEE 754 arithmetic, which -ffast-math, -ffinite-math-only or /fp:fast drops"
#endif
// GCC's parts of -ffast-math (Clang defines none of these macros).
#if defined(__ASSOCIATIVE_MATH__) || defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__)
#error "AlgebraicAL needs IEEE 754 arithmetic, which a part of -ffast-math (GCC's -funsafe-math-optimizations) drops"
#endif

#endif // ALGEBRAICAL_CORE_CONFIG_HPP
