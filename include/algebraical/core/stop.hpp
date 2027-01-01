/*!
 * \file algebraical/core/stop.hpp
 * \brief A way to stop a long computation from another thread: the computations whose time has no useful bound
 *        (factorisation, discrete logarithms) take a `stop_flag` and poll it between units of work. The convention is
 *        LogicAL's (`logical/core/stop.hpp`): a pointer to an atomic flag, null for none.
 */
#ifndef ALGEBRAICAL_CORE_STOP_HPP
#define ALGEBRAICAL_CORE_STOP_HPP

#include "config.hpp"

#include <atomic>
#include <stdexcept>

namespace algebraical {

  /*!
   * \brief A flag another thread may set to stop a computation that polls it; null for none, then never read (so a
   *        constant evaluation needs no atomic operation). Read with `memory_order_relaxed`: a computation that sees it
   *        late only stops a unit of work later.
   */
  using stop_flag = const std::atomic<bool>*;

  //! \brief The exception a computation throws when its stop flag is set.
  class stopped : public std::runtime_error
  {
  public:

    //! \brief The exception, its message naming the computation. \param[in] what The message.
    explicit stopped(const char* what) :
      std::runtime_error {what}
    {}
  };

  /*!
   * \brief Whether a stop flag asks the computation to stop.
   * \param[in] flag The flag, or null.
   * \return True when `flag` is set.
   */
  [[nodiscard]] constexpr bool stop_requested(stop_flag flag) noexcept
  {
    return flag != nullptr && flag->load(std::memory_order_relaxed);
  }

  namespace detail {

    /*!
     * \brief Throws when the flag asks to stop: the computations' one point of polling, so that their own loops carry
     *        no branch of it.
     * \param[in] flag The flag, or null.
     * \throws algebraical::stopped when `flag` is set.
     */
    constexpr void throw_if_stopped(stop_flag flag)
    {
      if (stop_requested(flag)) {
        throw stopped {"algebraical: stopped by its stop flag"};
      }
    }
  } // namespace detail
} // namespace algebraical

#endif // ALGEBRAICAL_CORE_STOP_HPP
