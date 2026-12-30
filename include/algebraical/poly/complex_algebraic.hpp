/*!
 * \file algebraical/poly/complex_algebraic.hpp
 * \brief Complex algebraic numbers, exact: \ref algebraical::complex_algebraic, a root of an irreducible integer
 *        polynomial named by its place among the roots \ref algebraical::complex_roots gives at 64 bits; the complex
 *        roots of a polynomial as such numbers, their exact equality, their arithmetic by resultants, the conjugate,
 *        the real and imaginary parts as real algebraic numbers.
 */
#ifndef ALGEBRAICAL_POLY_COMPLEX_ALGEBRAIC_HPP
#define ALGEBRAICAL_POLY_COMPLEX_ALGEBRAIC_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "../real/ball.hpp"
#include "../real/complex.hpp"
#include "algebraic.hpp"
#include "complex_roots.hpp"
#include "factor.hpp"
#include "functions.hpp"
#include "polynomial.hpp"

namespace algebraical {
  namespace detail {
    //! \brief `f(z) / f'(z)` in complex balls, `z` exact. \param[in] f The polynomial, of degree at least 1.
    //! \param[in] re,im The point's parts. \param[in] bits The precision. \return It (not finite when `f'(z)`'s
    //! ball holds 0).
    [[nodiscard]] constexpr real::complex_ball newton_quotient(const polynomial<integer>& f,
                                                               const real::bigfloat&      re,
                                                               const real::bigfloat&      im,
                                                               std::size_t                bits)
    {
      const real::complex_ball z     {real::ball {re}, real::ball {im}};
      const std::size_t        n     {f.coefficients().size()};
      real::complex_ball       value {real::ball {f.coefficient(n - 1), bits}, real::ball {}};
      real::complex_ball       slope {real::ball {}, real::ball {}};
      for (std::size_t k {n - 1}; k > 0; --k) {
        slope = add(mul(slope, z, bits), value, bits);
        value = add(mul(value, z, bits), real::complex_ball {real::ball {f.coefficient(k - 1), bits}, real::ball {}}, bits);
      }
      return div(value, slope, bits);
    }

    /*!
     * \brief A ball of `target` bits of the one root of `f` in `isolating`, by Newton's iteration from its midpoint,
     *        the bits doubled at each step from `from`, so that the whole costs about two steps at `target` bits;
     *        proven: a polynomial of degree `n` has a root within `n |f(z) / f'(z)|` of any `z`, and a disk inside
     *        `isolating`, which holds one root, holds that one.
     * \param[in] f The polynomial, of degree at least 1. \param[in] isolating A ball that holds one root of `f` and no
     *            other. \param[in] from The bits `isolating`'s midpoint is good to. \param[in] target The bits, past
     *            `from`. \param[in] stop Polled at each step.
     * \return The ball, within `2^(−target − 1)` of its larger part; nothing when `f'` vanishes on the way or the
     *         disk is wider than that or not inside `isolating`. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::optional<real::complex_ball> newton_ball(const polynomial<integer>& f,
                                                                          const real::complex_ball&  isolating,
                                                                          std::size_t                from,
                                                                          std::size_t                target,
                                                                          stop_flag                  stop = nullptr)
    {
      constexpr std::size_t guard {32};
      const std::size_t     w     {real::detail::checked_precision(target + guard)};
      real::bigfloat        re    {isolating.real().midpoint()};
      real::bigfloat        im    {isolating.imaginary().midpoint()};
      std::size_t           bits  {from};
      while (bits < w) {
        throw_if_stopped(stop);
        bits = std::min(2 * bits, w);
        const real::complex_ball step {newton_quotient(f, re, im, bits)};
        if (!step.is_finite()) {
          return std::nullopt;
        }
        re = sub(re, step.real().midpoint(), bits);
        im = sub(im, step.imaginary().midpoint(), bits);
      }
      const real::complex_ball q      {newton_quotient(f, re, im, w)};
      const real::bigfloat     degree {integer {f.degree()}};
      const real::bigfloat     r      {real::detail::up_mul(degree, real::detail::largest_modulus(q))};
      real::complex_ball       disk   {real::ball {re, r}, real::ball {im, r}};
      real::bigfloat           size   {real::detail::magnitude(re)};
      if (size < real::detail::magnitude(im)) {
        size = real::detail::magnitude(im);
      }
      if (real::detail::times_power_of_two(size, -real::detail::signed_bits(target) - 1) < r || !isolating.contains(disk)) {
        return std::nullopt;
      }
      return disk;
    }
  } // namespace detail


  /*!
   * \brief A complex algebraic number, exact: a root of an irreducible, primitive integer polynomial (its leading
   *        coefficient positive), named by its index among the roots that \ref complex_roots gives at 64 bits (a
   *        computation in exact arithmetic, so the same everywhere), with a complex ball that holds it and no other
   *        root of the polynomial, refined on demand.
   *
   * Equality is exact: the same minimal polynomial and the same index. A refinement takes the roots at twice the bits
   * and keeps the ball that meets the current one, the bits doubled again while more than one does (the balls of one
   * computation are disjoint and each holds one root, so the root's new ball meets the old, and any other one stops
   * meeting it once small enough). The sum and the product of two numbers are roots of the resultants
   * `res_y(f(y), g(x − y))` and `res_y(f(y), y^n g(x / y))`, as for \ref real_algebraic; a power `z^k` of the
   * square-free part of the characteristic polynomial of `z^k` over `Q(z)`; the reciprocal of `x^n f(1 / x)`; the
   * conjugate of `f` itself. In each case the result is the one candidate whose ball meets the ball the operation
   * gives on the operands' balls, all refined until one is left.
   */
  class complex_algebraic
  {
  private:

    //! \brief The precision of the balls that name the roots.
    static constexpr std::size_t base_precision {64};

    //! \brief A root from its parts. \param[in] minimal The minimal polynomial. \param[in] index Its index.
    //! \param[in] ball A ball that holds it alone. \param[in] precision The ball's precision.
    constexpr complex_algebraic(polynomial<integer> minimal,
                                std::size_t         index,
                                real::complex_ball  ball,
                                std::size_t         precision)
      : minimal_ {std::move(minimal)}
        , index_ {index}
        , ball_ {std::move(ball)}
        , precision_ {precision}
    {}

    //! \brief The roots of an irreducible polynomial. \param[in] f The polynomial, irreducible, primitive, its
    //! leading coefficient positive. \param[in] stop Polled in the isolation. \return Them, by index.
    [[nodiscard]] static constexpr std::vector<complex_algebraic> roots_of_factor(const polynomial<integer>& f,
                                                                                  stop_flag                  stop = nullptr)
    {
      std::vector<complex_root>      found {complex_roots(f, base_precision, stop)};
      std::vector<complex_algebraic> out;
      out.reserve(found.size());
      for (std::size_t k {0}; k < found.size(); ++k) {
        out.push_back(complex_algebraic {f, k, std::move(found[k].value), base_precision});
      }
      return out;
    }

    //! \brief The roots of every irreducible factor of a polynomial. \param[in] p The polynomial, nonzero.
    //! \param[in] stop Polled in the factorisation and the isolation. \return Them, factor by factor.
    [[nodiscard]] static constexpr std::vector<complex_algebraic> roots_of_all(const polynomial<integer>& p,
                                                                               stop_flag                  stop = nullptr)
    {
      std::vector<complex_algebraic> out;
      for (const polynomial_factor<integer>& part : factor(p, stop).factors) {
        for (complex_algebraic& z : roots_of_factor(part.factor, stop)) {
          out.push_back(std::move(z));
        }
      }
      return out;
    }

    //! \brief The operations whose result \ref select looks for.
    enum class operation : std::uint8_t
    {
      sum,        //!< `x + y`.
      product,    //!< `x · y`.
      reciprocal, //!< `1 / x`.
      conjugate,  //!< `x̄`.
      power       //!< `x^k`, `k` the rational `y`, a natural number.
    };

    /*!
     * \brief A ball that holds the result of an operation on the operands' balls, at their larger precision (the
     *        power by repeated squaring; a reciprocal indeterminate while `x`'s ball holds 0).
     * \param[in] op The operation. \param[in] x,y The operands. \return The ball.
     */
    [[nodiscard]] static constexpr real::complex_ball enclosure(operation                op,
                                                                const complex_algebraic& x,
                                                                const complex_algebraic& y)
    {
      const std::size_t w {std::max(x.precision_, y.precision_)};
      if (op == operation::sum) {
        return add(x.ball_, y.ball_, w);
      }
      if (op == operation::product) {
        return mul(x.ball_, y.ball_, w);
      }
      if (op == operation::reciprocal) {
        return div(real::complex_ball {real::ball {rational {1}, w}}, x.ball_, w);
      }
      if (op == operation::conjugate) {
        return conj(x.ball_);
      }
      real::complex_ball out  {real::ball {rational {1}, w}};
      real::complex_ball base {x.ball_};
      for (std::uint64_t e {y.to_rational().numerator().to<std::uint64_t>()}; e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
          out = mul(out, base, w);
        }
        base = mul(base, base, w);
      }
      return out;
    }

    /*!
     * \brief The one candidate whose ball meets the operation's ball: those that miss it are dropped, the others and
     *        the operands refined, until one is left (the result's ball always meets it).
     * \param[in] pool The candidates. \param[in] op The operation. \param[in] x,y The operands. \return The result.
     * \param[in] stop Polled at each refinement.
     */
    [[nodiscard]] static constexpr complex_algebraic select(std::vector<complex_algebraic> pool,
                                                            operation                      op,
                                                            complex_algebraic              x,
                                                            complex_algebraic              y,
                                                            stop_flag                      stop = nullptr)
    {
      real::complex_ball bounds {enclosure(op, x, y)};
      const auto         keep = [&] {
                                  std::erase_if(pool, [&](const complex_algebraic& c) { return !overlaps(c.ball_, bounds); });
                                };
      keep();
      while (pool.size() > 1) {
        for (complex_algebraic& c : pool) {
          c.refine(stop);
        }
        x.refine(stop);
        y.refine(stop);
        bounds = enclosure(op, x, y);
        keep();
      }
      return std::move(pool.at(0));
    }

    /*!
     * \brief Whether the real (or imaginary) part is the rational `m`: the roots of the minimal polynomial `f` with
     *        that part are `m + it` (or `t + im`) for the real roots `t` of `gcd(A, B)`, where `f(m + ix) = A + iB`
     *        (or `f(x + im)`), `A` and `B` rational; each is found among `f`'s roots by its ball (it is one of them,
     *        so the refinement ends), and the number is one of them or not.
     * \param[in] imaginary Whether the imaginary part. \param[in] m The rational. \param[in] stop Polled in the
     *            isolations and at each refinement. \return Whether.
     */
    [[nodiscard]] constexpr bool has_part(bool            imaginary,
                                          const rational& m,
                                          stop_flag       stop) const
    {
      using qpoly = polynomial<rational>;
      const polynomial<integer> f        {minimal_polynomial()};
      const qpoly               variable {rational {}, rational {1}};
      qpoly                     re       {m};
      qpoly                     im       {variable};
      if (imaginary) {
        re = variable;
        im = qpoly {m};
      }
      qpoly a {rational {}};
      qpoly b {rational {}};
      for (std::size_t k {f.coefficients().size()}; k > 0; --k) { // Horner's over Q(i): (A + iB)(re + i·im) + c
        const qpoly next_a {(a * re) - (b * im) + qpoly {rational {f.coefficients()[k - 1]}}};
        b = (a * im) + (b * re);
        a = next_a;
      }
      const std::vector<complex_algebraic> all {roots_of_factor(f, stop)};
      return std::ranges::any_of(real_algebraic::roots(gcd(a, b), stop), [&](const real_algebraic& t) {
                                   std::vector<complex_algebraic> pool {all};
                                   std::size_t                    bits {base_precision};
                                   const auto                     keep = [&] {
                                                                           real::ball         known {m, bits};
                                                                           real::ball         found {t.to_ball(bits, stop)};
                                                                           if (imaginary) {
                                                                             std::swap(known, found);
                                                                           }
                                                                           const real::complex_ball target {std::move(known), std::move(found)};
                                                                           std::erase_if(pool, [&target](const complex_algebraic& c) { return !overlaps(c.ball_, target); });
                                                                         };
                                   keep();
                                   while (pool.size() > 1) {
                                     for (complex_algebraic& c : pool) {
                                       c.refine(stop);
                                     }
                                     bits *= 2;
                                     keep();
                                   }
                                   return pool.at(0).index_ == index_;
                                 });
    }

    /*!
     * \brief The real or imaginary part when rational, found without the resultants of \ref real and \ref
     *        imaginary. `2·lc·Re z` (`lc` the minimal polynomial's leading coefficient) is an algebraic integer, so
     *        an integer when rational, which a ball of it tells (and as `2·lc·Im z`); it is then checked exactly
     *        (\ref has_part).
     * \param[in] imaginary Whether the imaginary part (else the real one). \param[in] stop Polled as \ref to_ball
     *            and \ref has_part poll it. \return The part, or nothing when irrational.
     */
    [[nodiscard]] constexpr std::optional<rational> rational_part(bool      imaginary,
                                                                  stop_flag stop) const
    {
      if (imaginary && is_real()) {
        return rational {};
      }
      if (is_rational()) {
        return to_rational();
      }
      if (is_real()) {
        return std::nullopt;
      }
      const integer          scale     {minimal_polynomial().coefficients().back() * integer {2}};
      std::size_t            precision {base_precision};
      std::optional<integer> candidate;
      bool                   none      {false};
      while (!candidate.has_value() && !none) {
        const real::complex_ball b    {to_ball(precision, stop)};
        real::ball               part {b.real()};
        if (imaginary) {
          part = b.imaginary();
        }
        part = part * real::ball {scale, precision};
        const integer low  {part.lower(precision).to_integer(real::rounding_mode::toward_positive)};
        const integer high {part.upper(precision).to_integer(real::rounding_mode::toward_negative)};
        none = low > high;
        if (low == high) {
          candidate = low;
        }
        precision *= 2;
      }
      if (none) {
        return std::nullopt;
      }
      rational value {std::move(candidate).value(), scale};
      if (has_part(imaginary, value, stop)) {
        return value;
      }
      return std::nullopt;
    }

    /*!
     * \brief A part in text: a rational as `p/q`, an irrational correctly rounded to `digits` significant digits, as
     *        \ref real_algebraic::to_string writes them; from balls, refined until the digits settle.
     * \param[in] imaginary Whether the imaginary part. \param[in] digits The digits, at least 1. \param[in] stop
     *            Polled at each refinement. \return The text.
     */
    [[nodiscard]] constexpr std::string part_text(bool        imaginary,
                                                  std::size_t digits,
                                                  stop_flag   stop) const
    {
      const std::optional<rational> exact {rational_part(imaginary, stop)};
      if (exact.has_value()) {
        return exact->to_string();
      }
      if (!imaginary && is_real()) { // a real number's digits by its real isolation, refined in one variable
        return to_real(stop).to_string(digits, stop);
      }
      std::size_t precision {(digits * 4) + 16};
      real::ball  part      {part_ball(imaginary, precision, stop)};
      while (part.lower(precision).to_string(digits) != part.upper(precision).to_string(digits)) {
        precision *= 2;
        part       = part_ball(imaginary, precision, stop);
      }
      return part.lower(precision).to_string(digits);
    }

    /*!
     * \brief A part as the nearest `double`: exact for a rational, else from balls refined until both ends round
     *        alike (an irrational is never halfway between two doubles).
     * \param[in] imaginary Whether the imaginary part. \param[in] stop Polled at each refinement. \return The double.
     */
    [[nodiscard]] constexpr double part_double(bool      imaginary,
                                               stop_flag stop) const
    {
      const std::optional<rational> exact {rational_part(imaginary, stop)};
      if (exact.has_value()) {
        return exact->to_double();
      }
      std::size_t precision {base_precision};
      real::ball  part      {part_ball(imaginary, precision, stop)};
      while (part.lower(precision).to_double() != part.upper(precision).to_double()) {
        precision *= 2;
        part       = part_ball(imaginary, precision, stop);
      }
      return part.lower(precision).to_double();
    }

    //! \brief A ball of a part. \param[in] imaginary Whether the imaginary part. \param[in] precision Its bits.
    //! \param[in] stop Polled as \ref to_ball polls it. \return It.
    [[nodiscard]] constexpr real::ball part_ball(bool        imaginary,
                                                 std::size_t precision,
                                                 stop_flag   stop) const
    {
      const real::complex_ball b {to_ball(precision, stop)};
      if (imaginary) {
        return b.imaginary();
      }
      return b.real();
    }

    //! \brief The polynomial `x^n f(1 / x)` of an irreducible `f` with `f(0) ≠ 0`, irreducible too.
    //! \param[in] f The polynomial. \return It, its leading coefficient positive.
    [[nodiscard]] static constexpr polynomial<integer> reversed(const polynomial<integer>& f)
    {
      std::vector<integer> c {f.coefficients()};
      std::ranges::reverse(c);
      return detail::positive_leading(polynomial<integer> {std::move(c)});
    }

  public:

    //! \brief A copy. \param[in] other The number.
    constexpr complex_algebraic(const complex_algebraic& other) = default;

    //! \brief Takes `other`'s value, leaving it zero, without allocating: `other` keeps an empty polynomial, which
    //!        reads as the minimal polynomial `x`, and the ball 0. \param[in,out] other The number.
    constexpr complex_algebraic(complex_algebraic&& other) noexcept
      : minimal_ {std::exchange(other.minimal_, polynomial<integer> {})}
        , index_ {std::exchange(other.index_, 0)}
        , ball_ {std::exchange(other.ball_, real::complex_ball {})}
        , precision_ {std::exchange(other.precision_, base_precision)}
    {}

    //! \brief A copy. \param[in] other The number. \return This number.
    constexpr complex_algebraic& operator=(const complex_algebraic& other) = default;

    //! \brief Takes `other`'s value, leaving it zero, without allocating. \param[in,out] other The number.
    //! \return This number.
    constexpr complex_algebraic& operator=(complex_algebraic&& other) noexcept
    {
      if (this != &other) {
        minimal_   = std::exchange(other.minimal_, polynomial<integer> {});
        index_     = std::exchange(other.index_, 0);
        ball_      = std::exchange(other.ball_, real::complex_ball {});
        precision_ = std::exchange(other.precision_, base_precision);
      }
      return *this;
    }

    constexpr ~complex_algebraic() = default;

    //! \brief Zero.
    constexpr complex_algebraic()
      : minimal_ {integer {}, integer {1}}
    {}

    //! \brief A rational. \param[in] value It.
    constexpr complex_algebraic(const rational& value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions)
      : minimal_ {-value.numerator(), value.denominator()}
        , ball_ {real::ball {value, base_precision}}
    {}

    //! \brief An integer. \param[in] value It.
    constexpr complex_algebraic(const integer& value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions)
      : complex_algebraic {rational {value}}
    {}

    //! \brief A built-in integer. \tparam T Its type. \param[in] value It.
    template <builtin_integer T>
    constexpr complex_algebraic(T value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number
      : complex_algebraic {rational {value}}
    {}

    /*!
     * \brief A real algebraic number: the real root of its minimal polynomial whose ball meets the number's, the
     *        balls refined until one does.
     * \param[in] x The number.
     */
    constexpr explicit complex_algebraic(const real_algebraic& x)
    {
      std::vector<complex_algebraic> pool {roots_of_factor(x.minimal_polynomial())};
      std::size_t                    bits {base_precision};
      const auto                     keep = [&] {
                                              const real::complex_ball target {x.to_ball(bits)};
                                              std::erase_if(pool, [&](const complex_algebraic& c) { return !overlaps(c.ball_, target); });
                                            };
      keep();
      while (pool.size() > 1) {
        for (complex_algebraic& c : pool) {
          c.refine();
        }
        bits *= 2;
        keep();
      }
      *this = std::move(pool.at(0));
    }

    //! \brief The imaginary unit `i`, the root of `x² + 1` above the real axis. \return It.
    [[nodiscard]] static constexpr complex_algebraic i()
    {
      std::vector<complex_algebraic> pool {roots_of_factor(polynomial<integer> {integer {1}, integer {}, integer {1}})};
      std::erase_if(pool, [](const complex_algebraic& c) { return c.ball_.imaginary().midpoint().is_negative(); });
      return std::move(pool.at(0)); // the balls of non-real roots keep off the real axis
    }

    /*!
     * \brief The distinct complex roots of an integer polynomial: factor by factor, as its factorisation orders them,
     *        each factor's as \ref complex_roots orders them at 64 bits.
     * \param[in] p The polynomial, nonzero. \param[in] stop Polled in the factorisation and the isolation.
     * \return The roots. \throws std::domain_error when it is zero. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr std::vector<complex_algebraic> roots(const polynomial<integer>& p,
                                                                        stop_flag                  stop = nullptr)
    {
      detail::require_nonzero(p.is_zero());
      return roots_of_all(p, stop);
    }

    //! \brief The distinct complex roots of a rational polynomial (those of its primitive part over the integers).
    //! \param[in] p The polynomial, nonzero. \param[in] stop Polled as for an integer polynomial. \return The roots.
    //! \throws std::domain_error when it is zero. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] static constexpr std::vector<complex_algebraic> roots(const polynomial<rational>& p,
                                                                        stop_flag                   stop = nullptr)
    {
      detail::require_nonzero(p.is_zero());
      return roots_of_all(detail::integer_part(p), stop);
    }

    /*!
     * \brief The number of a minimal polynomial and an index, as `minimal_polynomial()` and `index()` give them (for
     *        storage and transport).
     * \param[in] minimal The polynomial, irreducible (not checked; its content and the sign of its leading
     *            coefficient are divided out). \param[in] index The index, below its degree.
     * \param[in] stop Polled in the isolation of the roots.
     * \return The number. \throws std::domain_error when the polynomial is constant or the index past its roots.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr complex_algebraic from_index(const polynomial<integer>& minimal,
                                                                std::size_t                index,
                                                                stop_flag                  stop = nullptr)
    {
      if (minimal.degree() < 1) {
        throw std::domain_error {"complex_algebraic: a constant minimal polynomial"};
      }
      std::vector<complex_algebraic> all {roots_of_factor(detail::positive_leading(primitive_part(minimal)), stop)};
      if (index >= all.size()) {
        throw std::domain_error {"complex_algebraic: an index past the roots"};
      }
      return std::move(all[index]);
    }

    //! \brief The minimal polynomial: irreducible, primitive, its leading coefficient positive. \return It (a copy:
    //!        a moved-from number holds none, and answers `x`).
    [[nodiscard]] constexpr polynomial<integer> minimal_polynomial() const
    {
      if (minimal_.is_zero()) {
        return polynomial<integer> {integer {}, integer {1}};
      }
      return minimal_;
    }

    //! \brief The index among the minimal polynomial's roots at 64 bits. \return It.
    [[nodiscard]] constexpr std::size_t index() const noexcept
    {
      return index_;
    }

    //! \brief The degree, the minimal polynomial's. \return It, 1 for a rational.
    [[nodiscard]] constexpr std::size_t degree() const noexcept
    {
      return minimal_.is_zero() ? 1 : static_cast<std::size_t>(minimal_.degree());
    }

    //! \brief Whether the number is rational. \return Whether its degree is 1.
    [[nodiscard]] constexpr bool is_rational() const noexcept
    {
      return degree() == 1;
    }

    //! \brief Whether the number is real: its ball lies on the real axis (that of a non-real root keeps off it).
    //! \return Whether.
    [[nodiscard]] constexpr bool is_real() const noexcept
    {
      return ball_.is_real();
    }

    //! \brief The number as a rational. \return It. \throws std::domain_error when it is irrational.
    [[nodiscard]] constexpr rational to_rational() const
    {
      if (!is_rational()) {
        throw std::domain_error {"complex_algebraic: not rational"};
      }
      const polynomial<integer> m {minimal_polynomial()}; // a moved-from number's is `x`
      return rational {-m.coefficient(0), m.coefficient(1)};
    }

    /*!
     * \brief The number as a real algebraic number: the real root of its minimal polynomial whose interval's ball
     *        meets its own, both refined until one does.
     * \param[in] stop Polled in the isolation and at each refinement.
     * \return It. \throws std::domain_error when the number is not real. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr real_algebraic to_real(stop_flag stop = nullptr) const
    {
      if (!is_real()) {
        throw std::domain_error {"complex_algebraic: not real"};
      }
      std::vector<real_algebraic> pool {real_algebraic::roots(minimal_polynomial(), stop)};
      complex_algebraic           z    {*this};
      const auto                  keep = [&] {
                                           std::erase_if(pool, [&](const real_algebraic& r) {
                                                           return !overlaps(real::complex_ball {r.to_ball(z.precision_, stop)}, z.ball_);
                                                         });
                                         };
      keep();
      while (pool.size() > 1) {
        z.refine(stop);
        keep();
      }
      return std::move(pool.at(0));
    }

    //! \brief A ball of at least `precision` bits that holds the number (the roots' balls at that precision).
    //! \param[in] precision The precision, in bits. \param[in] stop Polled at each step of Newton's iteration and in
    //! the isolations. \return The ball.
    //! \throws std::invalid_argument for a precision of 0 or past `real::max_precision`.
    //! \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr real::complex_ball to_ball(std::size_t precision,
                                                       stop_flag   stop = nullptr) const
    {
      static_cast<void>(real::detail::checked_precision(precision));
      complex_algebraic z {*this};
      // A number not real by Newton's iteration first, the bits doubled at each step; the roots isolated again only
      // when that cannot prove its ball (a real number's ball keeps its imaginary part exactly 0 by isolation).
      std::optional<real::complex_ball> narrow;
      if (z.precision_ < precision && !z.ball_.is_real()) {
        narrow = detail::newton_ball(z.minimal_polynomial(), z.ball_, z.precision_, precision, stop);
      }
      if (narrow.has_value()) {
        z.ball_      = std::move(*narrow);
        z.precision_ = precision;
      }
      while (z.precision_ < precision) {
        z.refine(stop);
      }
      return z.ball_;
    }

    //! \brief The real part. \param[in] stop Polled as \ref sum polls it. \return `(z + z̄) / 2` (`z` itself when
    //! real), as a real algebraic number. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr real_algebraic real(stop_flag stop = nullptr) const
    {
      if (is_real()) {
        return to_real(stop);
      }
      return product(sum(*this, conj(*this, stop), stop), complex_algebraic {rational {1, 2}}, stop).to_real(stop);
    }

    //! \brief The imaginary part. \param[in] stop Polled as \ref sum polls it. \return `(z − z̄) · (−i / 2)` (0
    //! when `z` is real), as a real algebraic number. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr real_algebraic imaginary(stop_flag stop = nullptr) const
    {
      if (is_real()) {
        return real_algebraic {};
      }
      const complex_algebraic difference {sum(*this, product(conj(*this, stop), complex_algebraic {-1}, stop), stop)};
      return product(difference, product(i(), complex_algebraic {rational {-1, 2}}, stop), stop).to_real(stop);
    }

    /*!
     * \brief The number in text, `re + im i` (or `re - im i`, or `re` alone when real), each part as \ref
     *        real_algebraic::to_string writes it, without the resultants of \ref real and \ref imaginary, from
     *        balls, a rational part recognised exactly.
     * \param[in] digits The significant digits of an irrational part, at least 1. \param[in] stop Polled at each
     *            refinement. \return The text.
     * \throws std::invalid_argument when `digits` is 0. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::string to_string(std::size_t digits = 17,
                                                  stop_flag   stop   = nullptr) const
    {
      if (digits == 0) {
        throw std::invalid_argument {"complex_algebraic: at least one digit"};
      }
      std::string out {part_text(false, digits, stop)};
      if (is_real()) {
        return out;
      }
      const std::string im {part_text(true, digits, stop)};
      if (im.front() == '-') {
        out += " - " + im.substr(1) + "i";
      }
      else {
        out += " + " + im + "i";
      }
      return out;
    }

    /*!
     * \brief The nearest `double`s to the real and imaginary parts, without \ref real and \ref imaginary.
     * \param[in] stop Polled at each refinement. \return The two. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::pair<double, double> to_doubles(stop_flag stop = nullptr) const
    {
      return {part_double(false, stop), part_double(true, stop)};
    }

    //! \brief Equality, exact: the same minimal polynomial and the same index. \param[in] a,b The numbers.
    //! \return Whether they are equal.
    [[nodiscard]] friend constexpr bool operator==(const complex_algebraic& a,
                                                   const complex_algebraic& b)
    {
      return a.index_ == b.index_ && a.minimal_polynomial() == b.minimal_polynomial();
    }

    //! \brief The opposite. \param[in] x The number. \return `−x`, a root of `f(−x)`.
    [[nodiscard]] friend constexpr complex_algebraic operator-(const complex_algebraic& x)
    {
      return x * complex_algebraic {-1};
    }

    //! \brief The conjugate. \param[in] x The number. \param[in] stop Polled in the isolation and at each
    //! refinement. \return `x̄`, a root of the same polynomial. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] friend constexpr complex_algebraic conj(const complex_algebraic& x,
                                                          stop_flag                stop = nullptr)
    {
      if (x.is_real()) {
        return x;
      }
      return select(roots_of_factor(x.minimal_, stop), operation::conjugate, x, complex_algebraic {}, stop);
    }

    //! \brief The reciprocal. \param[in] stop Polled as \ref conj polls it. \return `1 / x`.
    //! \throws algebraical::division_by_zero when `x` is zero. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr complex_algebraic reciprocal(stop_flag stop = nullptr) const
    {
      if (is_rational()) {
        return complex_algebraic {rational {1} / to_rational()};
      }
      return select(roots_of_factor(reversed(minimal_), stop), operation::reciprocal, *this, complex_algebraic {}, stop);
    }

    //! \brief The sum. \param[in] a,b The addends. \param[in] stop Polled at each point of the resultants, in the
    //! factorisation and the isolation of their roots, and at each refinement. \return `a + b`.
    //! \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] friend constexpr complex_algebraic sum(const complex_algebraic& a,
                                                         const complex_algebraic& b,
                                                         stop_flag                stop)
    {
      if (a.is_rational() && b.is_rational()) {
        return complex_algebraic {a.to_rational() + b.to_rational()};
      }
      return select(roots_of_all(detail::sum_polynomial(a.minimal_polynomial(), b.minimal_polynomial(), stop), stop),
                    operation::sum, a, b, stop);
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr complex_algebraic operator+(const complex_algebraic& a,
                                                               const complex_algebraic& b)
    {
      return sum(a, b, nullptr);
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a − b`.
    [[nodiscard]] friend constexpr complex_algebraic operator-(const complex_algebraic& a,
                                                               const complex_algebraic& b)
    {
      return a + (-b);
    }

    //! \brief The product. \param[in] a,b The factors. \param[in] stop Polled as \ref sum polls it.
    //! \return `a · b`. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] friend constexpr complex_algebraic product(const complex_algebraic& a,
                                                             const complex_algebraic& b,
                                                             stop_flag                stop)
    {
      if (a.is_rational() && b.is_rational()) {
        return complex_algebraic {a.to_rational() * b.to_rational()};
      }
      if (a.is_rational() && a.to_rational().is_zero()) {
        return a;
      }
      if (b.is_rational() && b.to_rational().is_zero()) {
        return b;
      }
      return select(roots_of_all(detail::product_polynomial(a.minimal_polynomial(), b.minimal_polynomial(), stop), stop),
                    operation::product, a, b, stop);
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr complex_algebraic operator*(const complex_algebraic& a,
                                                               const complex_algebraic& b)
    {
      return product(a, b, nullptr);
    }

    //! \brief The quotient. \param[in] a,b The operands. \return `a / b`.
    //! \throws algebraical::division_by_zero when `b` is zero.
    [[nodiscard]] friend constexpr complex_algebraic operator/(const complex_algebraic& a,
                                                               const complex_algebraic& b)
    {
      return a * b.reciprocal();
    }

    /*!
     * \brief An integer power, by \ref power (the reciprocal's for a negative `k`).
     * \param[in] x The base. \param[in] k The exponent; `0^0` is 1. \return `x^k`.
     * \throws algebraical::division_by_zero when `x` is zero and `k` negative.
     * \param[in] stop Polled as \ref sum polls it.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr complex_algebraic pow(const complex_algebraic& x,
                                                         std::int64_t             k,
                                                         stop_flag                stop = nullptr)
    {
      if (k < 0) {
        return power(x.reciprocal(stop), 0U - static_cast<std::uint64_t>(k), stop);
      }
      return power(x, static_cast<std::uint64_t>(k), stop);
    }

  private:

    /*!
     * \brief A natural power: a rational's power; otherwise the constant `y^e mod f` when it is one, else a root of
     *        the square-free part of the characteristic polynomial of `x^e` (\ref detail::power_polynomial).
     * \param[in] x The base. \param[in] e The exponent. \return `x^e`.
     * \param[in] stop Polled as \ref sum polls it.
     */
    [[nodiscard]] static constexpr complex_algebraic power(const complex_algebraic& x,
                                                           std::uint64_t            e,
                                                           stop_flag                stop)
    {
      if (x.is_rational()) {
        const rational r {x.to_rational()};
        return complex_algebraic {rational {pow(r.numerator(), e), pow(r.denominator(), e)}};
      }
      const polynomial<rational> residue {detail::power_residue(detail::over_rationals(x.minimal_), e)};
      if (residue.degree() == 0) {
        return complex_algebraic {residue.coefficient(0)};
      }
      return select(roots_of_factor(detail::power_polynomial(x.minimal_, residue, stop), stop), operation::power, x,
                    complex_algebraic {integer {e}}, stop);
    }

    //! \brief Narrows the ball: the roots at twice the bits, the one ball that meets the current one kept (the bits
    //!        doubled again while more than one does). \param[in] stop Polled in the isolation.
    constexpr void refine(stop_flag stop = nullptr)
    {
      std::vector<real::complex_ball> meeting;
      while (meeting.size() != 1) {
        precision_ = real::detail::checked_precision(2 * precision_);
        meeting.clear();
        for (complex_root& r : complex_roots(minimal_polynomial(), precision_, stop)) {
          if (overlaps(r.value, ball_)) {
            meeting.push_back(std::move(r.value));
          }
        }
      }
      ball_ = std::move(meeting.front());
    }

    polynomial<integer> minimal_;                     //!< The minimal polynomial; empty (read as `x`) when moved from.
    std::size_t         index_     {0};               //!< The index among its roots at 64 bits.
    real::complex_ball  ball_;                        //!< A ball that holds the number and no other root.
    std::size_t         precision_ {base_precision};  //!< The ball's precision.
  };
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_COMPLEX_ALGEBRAIC_HPP
