/*!
 * \file algebraical/core/size.hpp
 * \brief Sizes computed without wrapping: the product and the sum of two `std::size_t`, which throw
 *        `std::length_error` where the plain operations would wrap around and size a container too small.
 */
#ifndef ALGEBRAICAL_CORE_SIZE_HPP
#define ALGEBRAICAL_CORE_SIZE_HPP

#include "config.hpp"

#include <cstddef>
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
} // namespace algebraical::detail

#endif // ALGEBRAICAL_CORE_SIZE_HPP
