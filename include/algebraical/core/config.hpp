/*!
 * \file algebraical/core/config.hpp
 * \brief The compilation modes AlgebraicAL refuses, checked by every header through the core.
 *
 *        `-ffast-math` (GCC, Clang), `-ffinite-math-only` and `/fp:fast` (MSVC) let the compiler reassociate and
 *        contract `double` operations and assume no infinity or NaN: a bound of an enclosure could then fall on the
 *        wrong side of its value, a conversion from a `double` read the wrong bits, a test of `NaN` vanish. The
 *        library refuses to compile under them rather than give answers it cannot vouch for. Free of includes, so
 *        that any core header may include it.
 */
#ifndef ALGEBRAICAL_CORE_CONFIG_HPP
#define ALGEBRAICAL_CORE_CONFIG_HPP

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0) || defined(_M_FP_FAST)
#error "AlgebraicAL needs IEEE 754 arithmetic, which -ffast-math, -ffinite-math-only or /fp:fast drops"
#endif

#endif // ALGEBRAICAL_CORE_CONFIG_HPP
