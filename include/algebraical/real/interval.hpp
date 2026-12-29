/*!
 * \file algebraical/real/interval.hpp
 * \brief Intervals of two `double`s, \ref algebraical::real::interval "interval": a fast enclosure, far cheaper than a
 *        \ref algebraical::real::ball "ball", for bounds that need no more than the `double` range and precision.
 *
 * An interval `[lower, upper]` stands for every real between its bounds. Each operation computes its bounds in the
 * hardware's arithmetic and then moves each one ulp outward (down for the lower bound, up for the upper), so that
 * the result holds the image of every point of its operands, whatever the rounding mode in force: every IEEE 754 mode
 * gives a result within one ulp of the exact one. Nothing changes the rounding mode, so all of it is `constexpr`.
 *
 * A bound is never a subnormal number: one that falls below the least normal `double` in magnitude is moved to zero
 * or to that least normal number, outward. A library built with `-ffast-math` may set the processor's flush-to-zero
 * and denormals-are-zero modes for the whole program; a subnormal result then reads as zero, and the bounds above
 * stay right. \ref algebraical::real::subnormals_flushed "subnormals_flushed()" tells whether those modes are on. The price: a subnormal `double` is entered
 * as `[0, 2^−1022]` (or its negative), not exactly, and an interval near 0 is at least `2^−1022` wide.
 *
 * The bounds are finite or infinite, never NaN; the lower one is never `+∞` nor the upper one `−∞`. An overflow
 * gives an infinite bound; an indeterminate form (`∞ − ∞`, a division by an interval holding 0) gives the whole
 * line, \ref algebraical::real::interval::entire "entire()". Where the bounds grow too wide, as where a computation
 * cancels, the caller turns to a ball: the interval is never wrong, only wide.
 *
 * The header refuses to compile where the hardware arithmetic is not IEEE's: under `-ffast-math` (or
 * `-ffinite-math-only`), MSVC's `/fp:fast`, or an evaluation in a wider format (`FLT_EVAL_METHOD` other than 0, as
 * with the x87). Two GCC flags no macro reveals are not supported either: `-funsafe-math-optimizations` and
 * `-freciprocal-math`, which turn `a / b` into `a · (1 / b)`.
 */
#ifndef ALGEBRAICAL_REAL_INTERVAL_HPP
#define ALGEBRAICAL_REAL_INTERVAL_HPP

#include <bit>
#include <cfloat>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "../rational/rational.hpp"
#include "ball.hpp"
#include "functions.hpp"
#include "value.hpp"

#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__ != 0) || defined(_M_FP_FAST)
#error "algebraical/real/interval.hpp: the bounds need IEEE 754 arithmetic, which -ffast-math (or /fp:fast) drops"
#endif
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD != 0
#error "algebraical/real/interval.hpp: the bounds need each double operation rounded to double (FLT_EVAL_METHOD 0)"
#endif

namespace algebraical::real {
  static_assert(std::numeric_limits<double>::is_iec559, "real::interval needs IEEE 754 doubles");

  namespace detail {
    //! \brief The bits of a `double`'s significand.
    inline constexpr std::size_t double_bits {53};

    //! \brief The least positive normal `double`, `2^−1022`.
    inline constexpr double least_normal {std::numeric_limits<double>::min()};

    /*!
     * \brief The bits of a `double`, out of the optimiser's sight at run time: a compiler that assumes IEEE's default
     *        environment may turn a test of the bits back into a comparison, which a denormals-are-zero mode answers
     *        as for 0.
     * \param[in] x The value. \return Its bits.
     */
    [[nodiscard]] constexpr std::uint64_t bits_of(double x) noexcept
    {
      auto bits {std::bit_cast<std::uint64_t>(x)};
#if defined(__GNUC__) || defined(__clang__)
      if (!std::is_constant_evaluated()) {
        asm volatile ("" : "+r" (bits)); // NOLINT(hicpp-no-assembler): an optimisation barrier only
      }
#endif
      return bits;
    }

    //! \brief Whether a `double`'s sign bit is set, read from its bits: a comparison would read a subnormal one as 0
    //! under denormals-are-zero. \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool sign_bit(double x) noexcept
    {
      return (bits_of(x) >> 63U) != 0;
    }

    //! \brief Whether a `double` is ±0, from its bits. \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool zero_bits(double x) noexcept
    {
      constexpr std::uint64_t magnitude_mask {0x7fffffffffffffffULL};
      return (bits_of(x) & magnitude_mask) == 0;
    }

    //! \brief Whether a `double` is subnormal, from its bits (so that a denormals-are-zero mode cannot hide it).
    //! \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool subnormal(double x) noexcept
    {
      constexpr std::uint64_t exponent_mask {0x7ff0000000000000ULL};
      constexpr std::uint64_t mantissa_mask {0x000fffffffffffffULL};
      const auto              bits          {bits_of(x)};
      return (bits & exponent_mask) == 0 && (bits & mantissa_mask) != 0;
    }

    //! \brief Whether a `double` is NaN, from its bits. \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool is_nan(double x) noexcept
    {
      constexpr std::uint64_t magnitude_mask {0x7fffffffffffffffULL};
      constexpr std::uint64_t infinity_bits  {0x7ff0000000000000ULL};
      return (bits_of(x) & magnitude_mask) > infinity_bits;
    }

    //! \brief Whether a `double` is finite, from its bits. \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool is_finite(double x) noexcept
    {
      constexpr std::uint64_t magnitude_mask {0x7fffffffffffffffULL};
      constexpr std::uint64_t infinity_bits  {0x7ff0000000000000ULL};
      return (bits_of(x) & magnitude_mask) < infinity_bits;
    }

    //! \brief Whether a `double` is normal: finite, nonzero, not subnormal. \param[in] x The value. \return Whether.
    [[nodiscard]] constexpr bool normal(double x) noexcept
    {
      constexpr std::uint64_t exponent_mask {0x7ff0000000000000ULL};
      const std::uint64_t     exponent      {bits_of(x) & exponent_mask};
      return exponent != 0 && exponent != exponent_mask;
    }

    //! \brief The next `double` above a finite or `−∞` one, from its bits. \param[in] x The value, normal or `−∞`,
    //! not `+∞`. \return It.
    [[nodiscard]] constexpr double next_above(double x) noexcept
    {
      const auto bits {std::bit_cast<std::uint64_t>(x)};
      return std::bit_cast<double>(x > 0 ? bits + 1 : bits - 1);
    }

    //! \brief The next `double` below a finite or `+∞` one, from its bits. \param[in] x The value, normal or `+∞`,
    //! not `−∞`. \return It.
    [[nodiscard]] constexpr double next_below(double x) noexcept
    {
      const auto bits {std::bit_cast<std::uint64_t>(x)};
      return std::bit_cast<double>(x > 0 ? bits - 1 : bits + 1);
    }

    /*!
     * \brief A lower bound of a value from a computed `double` within one ulp of it (any rounding mode), or flushed
     *        to zero from below `2^−1022`: one ulp below; 0 or `−2^−1022` below `2^−1022` in magnitude, so that no
     *        bound is subnormal; `−∞` kept and `+∞` (an overflow) made the largest `double`.
     * \param[in] x The computed value, not NaN. \return The bound.
     */
    [[nodiscard]] constexpr double outward_down(double x) noexcept
    {
      if (x == -std::numeric_limits<double>::infinity()) {
        return x;
      }
      if (x > least_normal || x <= -least_normal) {
        return next_below(x);
      }
      // Below 2^−1022: a nonzero value keeps its sign, read from its bits; a zero's sign is not trusted.
      return !zero_bits(x) && !sign_bit(x) ? 0.0 : -least_normal;
    }

    //! \brief An upper bound, as \ref outward_down mirrored. \param[in] x The computed value, not NaN.
    //! \return The bound.
    [[nodiscard]] constexpr double outward_up(double x) noexcept
    {
      if (x == std::numeric_limits<double>::infinity()) {
        return x;
      }
      if (x < -least_normal || x >= least_normal) {
        return next_above(x);
      }
      return !zero_bits(x) && sign_bit(x) ? 0.0 : least_normal;
    }

    /*!
     * \brief A `double` the caller gives, made a value of its own: under GCC's `-ffp-contract=fast` a product the
     *        caller computed could otherwise fuse with an addition of the interval's and skip the rounding that made
     *        the `double` the caller holds.
     * \param[in] x The value. \return It.
     */
    [[nodiscard]] constexpr double materialized(double x) noexcept
    {
#if defined(__GNUC__) || defined(__clang__)
      if (!std::is_constant_evaluated()) {
        asm volatile ("" : "+m" (x)); // NOLINT(hicpp-no-assembler): an optimisation barrier only
      }
#endif
      return x;
    }

    //! \brief `a + b`, rounded down, exact when a term is 0. \param[in] a,b The terms, not NaN, not opposite
    //! infinities (a lower bound is never `+∞`). \return It.
    [[nodiscard]] constexpr double sum_down(double a,
                                            double b) noexcept
    {
      if (a == 0) {
        return b;
      }
      if (b == 0) {
        return a;
      }
      return outward_down(a + b);
    }

    //! \brief `a + b`, rounded up, exact when a term is 0. \param[in] a,b The terms, not NaN, not opposite
    //! infinities (an upper bound is never `−∞`). \return It.
    [[nodiscard]] constexpr double sum_up(double a,
                                          double b) noexcept
    {
      if (a == 0) {
        return b;
      }
      if (b == 0) {
        return a;
      }
      return outward_up(a + b);
    }

    //! \brief `a · b` rounded down: exactly 0 when a factor is 0, `∞ · 0` included (a bound times nothing).
    //! \param[in] a,b The factors, not NaN. \return It.
    [[nodiscard]] constexpr double product_down(double a,
                                                double b) noexcept
    {
      return a == 0 || b == 0 ? 0.0 : outward_down(a * b);
    }

    //! \brief `a · b` rounded up, as \ref product_down. \param[in] a,b The factors, not NaN. \return It.
    [[nodiscard]] constexpr double product_up(double a,
                                              double b) noexcept
    {
      return a == 0 || b == 0 ? 0.0 : outward_up(a * b);
    }

    //! \brief `a / b` rounded down: exactly 0 for a dividend 0; NaN, to be left out, for two infinite bounds.
    //! \param[in] a The dividend, not NaN. \param[in] b The divisor, nonzero, not NaN. \return It.
    [[nodiscard]] constexpr double quotient_down(double a,
                                                 double b) noexcept
    {
      if (a == 0) {
        return 0.0;
      }
      const double q {a / b};
      return is_nan(q) ? q : outward_down(q);
    }

    //! \brief `a / b` rounded up, as \ref quotient_down. \param[in] a,b The operands. \return It.
    [[nodiscard]] constexpr double quotient_up(double a,
                                               double b) noexcept
    {
      if (a == 0) {
        return 0.0;
      }
      const double q {a / b};
      return is_nan(q) ? q : outward_up(q);
    }

    /*!
     * \brief A `double` rounded down to a lower bound of a bigfloat that already bounds a value from below: the
     *        nearest one, kept when normal and not above the bigfloat, else moved outward. Just below `2^−1022` the
     *        nearest `double` has fewer bits than the bigfloat and may be `2^−1022` itself, normal but above it.
     * \param[in] x The bigfloat, of 53 bits. \return The bound.
     */
    [[nodiscard]] constexpr double lower_double(const bigfloat& x)
    {
      if (x.is_zero()) {
        return 0.0;
      }
      const double d {x.to_double()};
      return normal(d) && bigfloat {d, double_bits} <= x ? d : outward_down(d);
    }

    //! \brief A `double` rounded up from a bigfloat that bounds a value from above, as \ref lower_double.
    //! \param[in] x The bigfloat, of 53 bits. \return The bound.
    [[nodiscard]] constexpr double upper_double(const bigfloat& x)
    {
      if (x.is_zero()) {
        return 0.0;
      }
      const double d {x.to_double()};
      return normal(d) && x <= bigfloat {d, double_bits} ? d : outward_up(d);
    }

    /*!
     * \brief An approximation of `√x` by Newton's iteration from the halved exponent's guess (within 7 %): four
     *        steps leave it within an ulp or two, in any rounding mode, at compile time as at run time.
     * \param[in] x The value, normal and positive. \return It.
     */
    [[nodiscard]] constexpr double root_guess(double x) noexcept
    {
      constexpr std::uint64_t bias  {0x1ff8000000000000ULL};
      double                  guess {std::bit_cast<double>((std::bit_cast<std::uint64_t>(x) >> 1U) + bias)};
      for (int step {0}; step < 4; ++step) {
        guess = 0.5 * (guess + (x / guess));
      }
      return guess;
    }

    /*!
     * \brief A lower bound of `√x`, checked: the guess lowered until its square, rounded up, is at most `x`.
     * \param[in] x The value, normal and positive (a lower bound, never `+∞`). \return It.
     */
    [[nodiscard]] constexpr double root_down(double x) noexcept
    {
      double root {root_guess(x)};
      while (outward_up(root * root) > x) {
        root = next_below(root);
      }
      return root;
    }

    /*!
     * \brief An upper bound of `√x`, checked: the guess raised until its square, rounded down, is at least `x`, or to
     *        `2^512`, above the root of every finite `double`: a mode that rounds down keeps the squares from there on
     *        at the largest `double`, never past `x`.
     * \param[in] x The value, normal and positive, or `+∞`. \return It.
     */
    [[nodiscard]] constexpr double root_up(double x) noexcept
    {
      if (x == std::numeric_limits<double>::infinity()) {
        return x;
      }
      constexpr double above_every_root {0x1p512};
      double           root             {root_guess(x)};
      while (root < above_every_root && outward_down(root * root) < x) {
        root = next_above(root);
      }
      return root;
    }
  } // namespace detail

  /*!
   * \brief Whether the processor flushes subnormal results to zero or reads subnormal operands as zero, as a
   *        library built with `-ffast-math` may make it do for the whole program. The bounds of
   *        \ref algebraical::real::interval stay right either way; other `double` code may lose its accuracy near 0.
   * \return Whether either mode is on.
   */
  [[nodiscard]] inline bool subnormals_flushed() noexcept
  {
    // Half the least normal double: 0 under flush-to-zero, and read as 0 by the comparison under denormals-are-zero.
    const volatile double least {detail::least_normal};
    const volatile double half  {least / 2};
    // The answer stored before returning: a compiler may otherwise move the comparison past a later change of mode.
    const volatile bool flushed {half == 0.0};
    return flushed;
  }

  /*!
   * \brief A closed interval of two `double`s, `[lower, upper]`, holding every real between them; each operation
   *        holds the image of every point of its operands (see the file's description).
   */
  class interval
  {
  public:

    //! \brief `[0, 0]`.
    constexpr interval() noexcept = default;

    /*!
     * \brief A `double`, exactly; a subnormal one as `[0, 2^−1022]` or `[−2^−1022, 0]`, no bound being subnormal.
     * \param[in] x The value. \throws std::invalid_argument when it is NaN or infinite.
     */
    constexpr explicit interval(double x)
    {
      x = detail::materialized(x);
      if (!detail::is_finite(x)) {
        throw std::invalid_argument {"interval: a value must be finite"};
      }
      lower_ = x;
      upper_ = x;
      if (detail::subnormal(x)) {
        lower_ = detail::outward_down(x);
        upper_ = detail::outward_up(x);
      }
    }

    /*!
     * \brief `[lower, upper]`, a subnormal bound moved outward to 0 or `±2^−1022`.
     * \param[in] lower,upper The bounds, `lower ≤ upper`, `lower < +∞`, `upper > −∞`.
     * \throws std::invalid_argument when a bound is NaN or they are out of order.
     */
    constexpr interval(double lower,
                       double upper)
    {
      lower = detail::materialized(lower);
      upper = detail::materialized(upper);
      if (detail::is_nan(lower) || detail::is_nan(upper) || lower > upper ||
          lower == std::numeric_limits<double>::infinity() || upper == -std::numeric_limits<double>::infinity()) {
        throw std::invalid_argument {"interval: the bounds must be ordered, the lower below +inf, the upper above -inf"};
      }
      lower_ = detail::subnormal(lower) ? detail::outward_down(lower) : lower;
      upper_ = detail::subnormal(upper) ? detail::outward_up(upper) : upper;
    }

    //! \brief The whole line, `[−∞, +∞]`. \return It.
    [[nodiscard]] static constexpr interval entire() noexcept
    {
      return bounded(-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity());
    }

    /*!
     * \brief The interval of a rational: the nearest `double`, exact when it is one, else moved one ulp each way.
     * \param[in] q The rational. \return It.
     */
    [[nodiscard]] static constexpr interval enclosing(const rational& q)
    {
      const double nearest {q.to_double()};
      if (!detail::subnormal(nearest) && detail::is_finite(nearest) && rational::from_double(nearest) == q) {
        return bounded(nearest, nearest);
      }
      return bounded(detail::outward_down(nearest), detail::outward_up(nearest));
    }

    /*!
     * \brief The interval of a ball: its ends rounded outward to `double`; the whole line for an indeterminate ball.
     * \param[in] b The ball. \return It.
     */
    [[nodiscard]] static constexpr interval enclosing(const ball& b)
    {
      if (!b.is_finite()) {
        return entire();
      }
      const bigfloat low  {sub(b.midpoint(), b.radius(), detail::double_bits, rounding_mode::toward_negative)};
      const bigfloat high {add(b.midpoint(), b.radius(), detail::double_bits, rounding_mode::toward_positive)};
      return bounded(detail::lower_double(low), detail::upper_double(high));
    }

    //! \brief The lower bound. \return It.
    [[nodiscard]] constexpr double lower() const noexcept
    {
      return lower_;
    }

    //! \brief The upper bound. \return It.
    [[nodiscard]] constexpr double upper() const noexcept
    {
      return upper_;
    }

    //! \brief `upper − lower`, rounded up; 0 for a single value. \return It.
    [[nodiscard]] constexpr double width() const noexcept
    {
      if (upper_ == lower_) {
        return 0.0;
      }
      return detail::sum_up(upper_, -lower_);
    }

    //! \brief The largest `|x|` of the interval, exactly. \return It.
    [[nodiscard]] constexpr double magnitude() const noexcept
    {
      return -lower_ > upper_ ? -lower_ : upper_;
    }

    //! \brief Whether `x` lies in it. \param[in] x The value. \return Whether; false for NaN.
    [[nodiscard]] constexpr bool contains(double x) const noexcept
    {
      // A denormals-are-zero mode compares a subnormal as 0; no bound being subnormal, its sign alone places it.
      if (detail::subnormal(x)) {
        return detail::sign_bit(x) ? lower_ < 0 && 0 <= upper_ : lower_ <= 0 && 0 < upper_;
      }
      return lower_ <= x && x <= upper_;
    }

    //! \brief Whether 0 lies in it, as for a divisor. \return Whether.
    [[nodiscard]] constexpr bool contains_zero() const noexcept
    {
      return lower_ <= 0 && 0 <= upper_;
    }

    //! \brief Whether it is the whole line. \return Whether.
    [[nodiscard]] constexpr bool is_entire() const noexcept
    {
      return lower_ == -std::numeric_limits<double>::infinity() && upper_ == std::numeric_limits<double>::infinity();
    }

    /*!
     * \brief The ball of the interval, holding it: the midpoint of its bounds to `precision` bits and the radius to
     *        the farther bound; indeterminate for an infinite bound.
     * \param[in] precision The midpoint's precision. \return It.
     * \throws std::invalid_argument when the precision is 0 or above \ref max_precision.
     */
    [[nodiscard]] constexpr ball to_ball(std::size_t precision = detail::double_bits) const
    {
      if (lower_ == -std::numeric_limits<double>::infinity() || upper_ == std::numeric_limits<double>::infinity()) {
        return ball::indeterminate(precision);
      }
      const bigfloat low    {lower_, detail::double_bits};
      const bigfloat high   {upper_, detail::double_bits};
      const bigfloat middle {mul(add(low, high, precision, rounding_mode::nearest_even), bigfloat {0.5}, precision,
                                 rounding_mode::nearest_even)};
      const bigfloat above  {sub(high, middle, radius_precision, rounding_mode::toward_positive)};
      const bigfloat below  {sub(middle, low, radius_precision, rounding_mode::toward_positive)};
      // No `?:` between the two: MSVC evaluates it wrongly during compilation.
      if (below < above) {
        return ball {middle, above};
      }
      return ball {middle, below};
    }

    //! \brief `−x`, exactly. \param[in] x The interval. \return It.
    [[nodiscard]] friend constexpr interval operator-(const interval& x) noexcept
    {
      return bounded(-x.upper_, -x.lower_);
    }

    //! \brief The sum. \param[in] x,y The terms. \return It.
    [[nodiscard]] friend constexpr interval operator+(const interval& x,
                                                      const interval& y) noexcept
    {
      return bounded(detail::sum_down(x.lower_, y.lower_), detail::sum_up(x.upper_, y.upper_));
    }

    //! \brief The difference. \param[in] x,y The terms. \return It.
    [[nodiscard]] friend constexpr interval operator-(const interval& x,
                                                      const interval& y) noexcept
    {
      return bounded(detail::sum_down(x.lower_, -y.upper_), detail::sum_up(x.upper_, -y.lower_));
    }

    //! \brief The product: the least and greatest products of the bounds. \param[in] x,y The factors. \return It.
    [[nodiscard]] friend constexpr interval operator*(const interval& x,
                                                      const interval& y) noexcept
    {
      using detail::product_down;
      using detail::product_up;
      return bounded(least(least(product_down(x.lower_, y.lower_), product_down(x.lower_, y.upper_)),
                           least(product_down(x.upper_, y.lower_), product_down(x.upper_, y.upper_))),
                     greatest(greatest(product_up(x.lower_, y.lower_), product_up(x.lower_, y.upper_)),
                              greatest(product_up(x.upper_, y.lower_), product_up(x.upper_, y.upper_))));
    }

    /*!
     * \brief The quotient: the whole line when the divisor holds 0 (see \ref contains_zero); otherwise the least and
     *        greatest quotients of the bounds, a quotient of two infinite bounds left out.
     * \param[in] x The dividend. \param[in] y The divisor. \return It.
     */
    [[nodiscard]] friend constexpr interval operator/(const interval& x,
                                                      const interval& y) noexcept
    {
      if (y.contains_zero()) {
        return entire();
      }
      using detail::quotient_down;
      using detail::quotient_up;
      return bounded(least(least(quotient_down(x.lower_, y.lower_), quotient_down(x.lower_, y.upper_)),
                           least(quotient_down(x.upper_, y.lower_), quotient_down(x.upper_, y.upper_))),
                     greatest(greatest(quotient_up(x.lower_, y.lower_), quotient_up(x.lower_, y.upper_)),
                              greatest(quotient_up(x.upper_, y.lower_), quotient_up(x.upper_, y.upper_))));
    }

    /*!
     * \brief The square root of the interval's nonnegative part: a lower bound below 0, as rounding leaves on a
     *        quantity known nonnegative, taken as 0.
     * \param[in] x The interval. \return It.
     * \throws std::domain_error when the whole interval is negative.
     */
    [[nodiscard]] friend constexpr interval sqrt(const interval& x)
    {
      if (x.upper_ < 0) {
        throw std::domain_error {"interval: the square root of a negative interval"};
      }
      const double low  {x.lower_ > 0 ? detail::root_down(x.lower_) : 0.0};
      const double high {x.upper_ > 0 ? detail::root_up(x.upper_) : 0.0};
      return bounded(low, high);
    }

    //! \brief `x²`, its lower bound at least 0 (tighter than `x · x` when the interval holds 0).
    //! \param[in] x The interval. \return It.
    [[nodiscard]] friend constexpr interval square(const interval& x) noexcept
    {
      double near {0.0};
      if (!x.contains_zero()) {
        near = x.lower_ > 0 ? x.lower_ : -x.upper_;
      }
      const double far  {x.magnitude()};
      const double low  {near == 0 ? 0.0 : detail::outward_down(near * near)};
      return bounded(low < 0 ? 0.0 : low, far == 0 ? 0.0 : detail::outward_up(far * far));
    }

    //! \brief `|x|`, exactly. \param[in] x The interval. \return It.
    [[nodiscard]] friend constexpr interval abs(const interval& x) noexcept
    {
      if (x.contains_zero()) {
        return bounded(0.0, x.magnitude());
      }
      if (x.lower_ > 0) {
        return x;
      }
      return -x;
    }

    //! \brief The least interval holding both. \param[in] x,y The intervals. \return It.
    [[nodiscard]] friend constexpr interval hull(const interval& x,
                                                 const interval& y) noexcept
    {
      return bounded(x.lower_ < y.lower_ ? x.lower_ : y.lower_, x.upper_ > y.upper_ ? x.upper_ : y.upper_);
    }

    //! \brief Equal bounds. \param[in] x,y The intervals. \return Whether.
    [[nodiscard]] friend constexpr bool operator==(const interval& x,
                                                   const interval& y) noexcept = default;

  private:

    double lower_ {}; //!< The lower bound: finite or `−∞`, never subnormal.
    double upper_ {}; //!< The upper bound: finite or `+∞`, never subnormal.

    //! \brief An interval from bounds known valid. \param[in] lower,upper The bounds. \return It.
    [[nodiscard]] static constexpr interval bounded(double lower,
                                                    double upper) noexcept
    {
      interval out {};
      out.lower_ = lower;
      out.upper_ = upper;
      return out;
    }

    //! \brief The lesser, a NaN (a quotient left out) ignored. \param[in] a,b The values. \return It.
    [[nodiscard]] static constexpr double least(double a,
                                                double b) noexcept
    {
      return detail::is_nan(b) || a < b ? a : b;
    }

    //! \brief The greater, a NaN ignored. \param[in] a,b The values. \return It.
    [[nodiscard]] static constexpr double greatest(double a,
                                                   double b) noexcept
    {
      return detail::is_nan(b) || a > b ? a : b;
    }
  };
} // namespace algebraical::real

#endif // ALGEBRAICAL_REAL_INTERVAL_HPP
