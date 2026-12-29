/*!
 * \file algebraical/core/error.hpp
 * \brief The library's own exception types, each derived from the standard one that names its kind, so that a handler
 *        of the standard type still catches it.
 */
#ifndef ALGEBRAICAL_CORE_ERROR_HPP
#define ALGEBRAICAL_CORE_ERROR_HPP

#include "config.hpp"

#include <stdexcept>

namespace algebraical {

  //! \brief A division by zero: of an integer, a rational, a residue or a polynomial, or the inverse of zero in a field.
  class division_by_zero : public std::domain_error
  {
  public:

    //! \brief The exception, its message naming the operation. \param[in] what The message.
    explicit division_by_zero(const char* what) :
      std::domain_error {what}
    {}
  };
} // namespace algebraical

#endif // ALGEBRAICAL_CORE_ERROR_HPP
