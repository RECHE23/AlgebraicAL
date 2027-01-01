/*!
 * \file algebraical/core/size.hpp
 * \brief Sizes computed without wrapping: the product and the sum of two `std::size_t`, which throw
 *        `std::length_error` where the plain operations would wrap around and size a container too small, and a
 *        64-bit count, exponent or shift made a `std::size_t`, which throws where a 32-bit one would cut it.
 */
#ifndef ALGEBRAICAL_CORE_SIZE_HPP
#define ALGEBRAICAL_CORE_SIZE_HPP

#include "config.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>

namespace algebraical::detail {

  //! \brief `a · b`, checked. \param[in] a,b The sizes. \return The product.
  //! \throws std::length_error when it does not fit a `std::size_t`.
  [[nodiscard]] constexpr std::size_t checked_product(std::size_t a,
                                                      std::size_t b)
  {
    if (b != 0 && a > std::numeric_limits<std::size_t>::max() / b) {
      throw std::length_error {"algebraical: a size past std::size_t"};
    }
    return a * b;
  }

  //! \brief `a + b`, checked. \param[in] a,b The sizes. \return The sum.
  //! \throws std::length_error when it does not fit a `std::size_t`.
  [[nodiscard]] constexpr std::size_t checked_sum(std::size_t a,
                                                  std::size_t b)
  {
    if (a > std::numeric_limits<std::size_t>::max() - b) {
      throw std::length_error {"algebraical: a size past std::size_t"};
    }
    return a + b;
  }

  /*!
   * \brief A 64-bit count, exponent or shift as a `std::size_t`, checked: a 32-bit build would cut it to its low
   *        bits, so that `x^(2^32)` became `x^0`, where it must refuse.
   * \param[in] n The value. \param[in] largest The largest accepted, `std::size_t`'s largest but in a test.
   * \return `n`. \throws std::length_error when `n` passes `largest`.
   */
  [[nodiscard]] constexpr std::size_t checked_size(std::uint64_t n,
                                                   std::uint64_t largest = std::numeric_limits<std::size_t>::max())
  {
    if (n > largest) {
      throw std::length_error {"algebraical: a size past std::size_t"};
    }
    return static_cast<std::size_t>(n);
  }

  /*!
   * \brief A signed 64-bit count, exponent or shift as a `std::size_t`, checked (\ref checked_size).
   * \param[in] n The value, at least 0. \param[in] largest The largest accepted.
   * \return `n`. \throws std::length_error when `n` is negative or passes `largest`.
   */
  [[nodiscard]] constexpr std::size_t checked_size(std::int64_t  n,
                                                   std::uint64_t largest = std::numeric_limits<std::size_t>::max())
  {
    if (n < 0) {
      throw std::length_error {"algebraical: a negative size"};
    }
    return checked_size(static_cast<std::uint64_t>(n), largest);
  }
} // namespace algebraical::detail

#endif // ALGEBRAICAL_CORE_SIZE_HPP
