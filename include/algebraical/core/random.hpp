/*!
 * \file algebraical/core/random.hpp
 * \brief A small deterministic pseudo-random generator usable in constant evaluation, for the randomised algorithms
 *        (the bases of probabilistic primality tests, the walks of Pollard's rho) and for the test generators.
 *
 *        Its one key idea: the stream is a pure function of the seed (SplitMix64), so a randomised algorithm is
 *        reproducible to the bit, at compile time as at run time, on every platform.
 *
 *        LogicAL holds a copy of this code, which its weekly tools/check_shared_core.py keeps identical: a change
 *        here goes to LogicAL too.
 */
#ifndef ALGEBRAICAL_CORE_RANDOM_HPP
#define ALGEBRAICAL_CORE_RANDOM_HPP

#include "config.hpp"

#include <cstdint>

namespace algebraical {

  //! \brief SplitMix64: a 64-bit generator with one word of state. Not for cryptography.
  class splitmix64
  {
  public:

    constexpr explicit splitmix64(std::uint64_t seed = 0) noexcept : state_ {seed}
    {}

    //! \brief The next 64-bit word of the stream.
    constexpr std::uint64_t next() noexcept
    {
      state_ += 0x9E3779B97F4A7C15ULL;
      std::uint64_t z {state_};
      z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
      z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
      return z ^ (z >> 31U);
    }

    //! \brief A value in `[0, bound)`, `bound` nonzero: a multiply-shift of the high 32 bits for a bound that fits in
    //!        32 bits (no 128-bit arithmetic, which MSVC lacks), the remainder of the word otherwise. Not uniform: each
    //!        value comes from `⌊2^32 / bound⌋` or one more of the draws (`2^64` past 32 bits), so its probability is off
    //!        by at most one part in `⌊2^32 / bound⌋`: little for the small bounds the library draws, and no matter for
    //!        what it draws (curves, polynomials, starting points), where a bias costs no correctness.
    constexpr std::uint64_t below(std::uint64_t bound) noexcept
    {
      if (bound <= 0xFFFFFFFFULL) {
        return ((next() >> 32U) * bound) >> 32U;
      }
      return next() % bound;
    }

  private:

    std::uint64_t state_;
  };
} // namespace algebraical

#endif // ALGEBRAICAL_CORE_RANDOM_HPP
