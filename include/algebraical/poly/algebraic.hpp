/*!
 * \file algebraical/poly/algebraic.hpp
 * \brief Real algebraic numbers, exact: \ref algebraical::real_algebraic, a rational or an irrational root of an
 *        irreducible integer polynomial held by an isolating interval; the real roots of a polynomial as such
 *        numbers, their exact comparison, their arithmetic by resultants, their powers and their real roots.
 */
#ifndef ALGEBRAICAL_POLY_ALGEBRAIC_HPP
#define ALGEBRAICAL_POLY_ALGEBRAIC_HPP

#include <algorithm>
#include <compare>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "../core/stop.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "../real/ball.hpp"
#include "factor.hpp"
#include "functions.hpp"
#include "modular.hpp"
#include "polynomial.hpp"
#include "real_roots.hpp"
#include "roots.hpp"

namespace algebraical {

  namespace detail {

    /*!
     * \brief The polynomial of degree below `n` through `(t, values[t])` for `t = 0, …, n − 1`, by Newton's divided
     *        differences over the rationals, then scaled to a primitive integer polynomial.
     * \param[in] values The values, `n` of them, not all zero. \return The polynomial, primitive.
     * \param[in] stop Polled at each column of the differences.
     */
    [[nodiscard]] constexpr polynomial<integer> interpolate(const std::vector<integer>& values,
                                                            stop_flag                   stop = nullptr)
    {
      const std::size_t     n {values.size()};
      std::vector<rational> differences(values.begin(), values.end());
      for (std::size_t k {1}; k < n; ++k) {
        algebraical::detail::throw_if_stopped(stop);
        for (std::size_t i {n - 1}; i >= k; --i) {
          differences[i] = (differences[i] - differences[i - 1]) / rational {integer {static_cast<std::uint64_t>(k)}};
        }
      }
      // Newton's form to the monomials: p = d[n − 1], then p ← p · (x − i) + d[i] for i = n − 2, …, 0.
      std::vector<rational> p {differences[n - 1]};
      for (std::size_t i {n - 1}; i > 0; --i) {
        const rational        point {integer {static_cast<std::uint64_t>(i - 1)}};
        std::vector<rational> next(p.size() + 1);
        for (std::size_t j {0}; j < p.size(); ++j) {
          next[j + 1] += p[j];
          next[j]     -= point * p[j];
        }
        next[0] += differences[i - 1];
        p        = std::move(next);
      }
      return integer_part(polynomial<rational> {std::move(p)});
    }

    /*!
     * \brief A polynomial whose roots are the sums `α + β` of a root of `f` and one of `g`: `res_y(f(y), g(x − y))`,
     *        interpolated from its `m·n + 1` values at `x = 0, …, m·n`.
     * \param[in] f,g The polynomials, of degree at least 1. \return It, primitive.
     * \param[in] stop Polled at each point.
     */
    [[nodiscard]] constexpr polynomial<integer> sum_polynomial(const polynomial<integer>& f,
                                                               const polynomial<integer>& g,
                                                               stop_flag                  stop = nullptr)
    {
      const auto           count {static_cast<std::size_t>(f.degree() * g.degree()) + 1};
      std::vector<integer> values;
      values.reserve(count);
      for (std::size_t t {0}; t < count; ++t) {
        algebraical::detail::throw_if_stopped(stop);
        const polynomial<integer> shifted {compose(g, polynomial<integer> {integer {static_cast<std::uint64_t>(t)},
                                                                           integer {-1}})};
        values.push_back(resultant(f, shifted));
      }
      return interpolate(values, stop);
    }

    /*!
     * \brief A polynomial whose roots are the products `α·β` of a root of `f` and one of `g`, which has no root 0:
     *        `res_y(f(y), y^n g(x / y))`, interpolated from its values at `x = 0, …, m·n`.
     * \param[in] f,g The polynomials, of degree at least 1, `g(0) ≠ 0`. \return It, primitive.
     * \param[in] stop Polled at each point.
     */
    [[nodiscard]] constexpr polynomial<integer> product_polynomial(const polynomial<integer>& f,
                                                                   const polynomial<integer>& g,
                                                                   stop_flag                  stop = nullptr)
    {
      const auto           n     {static_cast<std::size_t>(g.degree())};
      const auto           count {(static_cast<std::size_t>(f.degree()) * n) + 1};
      std::vector<integer> values;
      values.reserve(count);
      for (std::size_t t {0}; t < count; ++t) {
        algebraical::detail::throw_if_stopped(stop);
        // y^n g(t / y) = Σ g_i t^i y^(n − i).
        std::vector<integer> scaled(n + 1);
        integer              power {1};
        for (std::size_t i {0}; i <= n; ++i) {
          scaled[n - i] = g.coefficient(i) * power;
          power        *= integer {static_cast<std::uint64_t>(t)};
        }
        values.push_back(resultant(f, polynomial<integer> {std::move(scaled)}));
      }
      return interpolate(values, stop);
    }

    /*!
     * \brief `y^k mod f` over the rationals, by repeated squaring: the coordinates of `α^k` on `1, α, …, α^(n−1)`
     *        for a root `α` of `f`.
     * \param[in] f The polynomial, of degree at least 2. \param[in] k The power. \return The remainder.
     */
    [[nodiscard]] constexpr polynomial<rational> power_residue(const polynomial<rational>& f,
                                                               std::uint64_t               k)
    {
      polynomial<rational> out  {rational {1}};
      polynomial<rational> base {rational {}, rational {1}};
      for (std::uint64_t e {k}; e != 0; e >>= 1U) {
        if ((e & 1U) != 0) {
          out = div_rem(out * base, f).remainder;
        }
        base = div_rem(base * base, f).remainder;
      }
      return out;
    }

    /*!
     * \brief The minimal polynomial of `α^k` for a root `α` of an irreducible `f` of degree `n`, when `r(y) = y^k mod f`
     *        is not a constant: with `r = R / D`, `R` an integer polynomial, the values `res_y(f(y), D·t − R(y))` at
     *        `t = 0, …, n` interpolate `lc(f)^deg R · D^n · ∏ (x − α_i^k)`, the characteristic polynomial of `α^k`
     *        over `Q(α)`, a power of its minimal polynomial: its square-free part.
     * \param[in] f The polynomial. \param[in] r `y^k mod f`, of degree at least 1.
     * \return The minimal polynomial, primitive, its leading coefficient positive.
     * \param[in] stop Polled at each point.
     */
    [[nodiscard]] constexpr polynomial<integer> power_polynomial(const polynomial<integer>&  f,
                                                                 const polynomial<rational>& r,
                                                                 stop_flag                   stop = nullptr)
    {
      integer scale {1};
      for (const rational& c : r.coefficients()) {
        scale = lcm(scale, c.denominator());
      }
      std::vector<integer> lowered;
      lowered.reserve(r.coefficients().size());
      for (const rational& c : r.coefficients()) {
        lowered.push_back(-(c.numerator() * (scale / c.denominator())));
      }
      const auto           count {static_cast<std::size_t>(f.degree()) + 1};
      std::vector<integer> values;
      values.reserve(count);
      for (std::size_t t {0}; t < count; ++t) {
        algebraical::detail::throw_if_stopped(stop);
        std::vector<integer> h {lowered};
        h[0] += scale * integer {static_cast<std::uint64_t>(t)};
        values.push_back(resultant(f, polynomial<integer> {std::move(h)}));
      }
      const polynomial<integer> p {interpolate(values, stop)};
      return positive_leading(*divide_if_exact(p, gcd(p, derivative(p))));
    }

    //! \brief An integer polynomial over the rationals. \param[in] p The polynomial. \return It.
    [[nodiscard]] constexpr polynomial<rational> over_rationals(const polynomial<integer>& p)
    {
      std::vector<rational> out;
      out.reserve(p.coefficients().size());
      for (const integer& c : p.coefficients()) {
        out.emplace_back(c);
      }
      return polynomial<rational> {std::move(out)};
    }

    //! \brief `p(a·x + b)` for rationals `a ≠ 0` and `b`, made a primitive integer polynomial with a positive
    //!        leading coefficient (irreducible with `p`). \param[in] p The polynomial. \param[in] a,b The
    //!        substitution. \return It.
    [[nodiscard]] constexpr polynomial<integer> substitute(const polynomial<integer>& p,
                                                           const rational&            a,
                                                           const rational&            b)
    {
      return positive_leading(integer_part(compose(over_rationals(p), polynomial<rational> {b, a})));
    }
  } // namespace detail

  class real_algebraic;

  namespace detail {
    [[nodiscard]] constexpr std::optional<int> compare_within(const real_algebraic& a,
                                                              const real_algebraic& b,
                                                              std::size_t           refinements);
  } // namespace detail

  /*!
   * \brief A real algebraic number, exact: a rational, or an irrational root of an irreducible integer polynomial
   *        held by an open interval with dyadic ends that holds it and no other root of the polynomial.
   *
   * Its comparison is exact, refining the intervals (Abbott's quadratic refinement) until they part; two roots of
   * one polynomial are equal when it changes sign on the intervals' intersection. The sum and the product of two
   * irrationals are roots of resultants (`res_y(f(y), g(x − y))`, `res_y(f(y), y^n g(x / y))`), interpolated from
   * their values at small integers and factored; the root is the factor's that the intervals' sum or product meets
   * alone. With a rational operand a substitution `p(a·x + b)` stands for the resultant.
   */
  class real_algebraic
  {
  private:

    //! \brief A root of an irreducible factor: rational (`point`), or isolated.
    struct candidate
    {
      polynomial<integer>   factor; //!< The factor, irreducible.
      detail::isolated_root root;   //!< Its isolating interval, when irrational.
      bool                  point;  //!< Whether the root is rational, `value`.
      rational              value;  //!< The rational root.
    };

    //! \brief An irrational number from its minimal polynomial and isolating interval.
    //! \param[in] minimal The polynomial. \param[in] root The interval.
    constexpr real_algebraic(polynomial<integer>   minimal,
                             detail::isolated_root root)
      : minimal_ {std::move(minimal)}
        , root_ {std::move(root)}
    {}

    //! \brief The number of a candidate. \param[in] c The candidate. \return The number.
    [[nodiscard]] static constexpr real_algebraic from(candidate c)
    {
      if (c.point) {
        return real_algebraic {std::move(c.value)};
      }
      return real_algebraic {std::move(c.factor), std::move(c.root)};
    }

    /*!
     * \brief The real roots of an irreducible polynomial as candidates: its root when linear, else its isolated
     *        roots with the sign on the left of each (never 0: an irrational root never sits at a dyadic end).
     * \param[in] factor The polynomial, irreducible, of degree at least 1. \return The candidates.
     * \param[in] stop Polled at each node of the isolation.
     */
    [[nodiscard]] static constexpr std::vector<candidate> candidates(const polynomial<integer>& factor,
                                                                     stop_flag                  stop = nullptr)
    {
      std::vector<candidate> out;
      if (factor.degree() == 1) {
        out.push_back({.factor = factor, .root  = {},
                       .point  = true, .value = rational {-factor.coefficient(0), factor.coefficient(1)}});
        return out;
      }
      std::vector<detail::isolated_root> found;
      detail::isolate_square_free(factor.coefficients(), 0, found, stop);
      for (detail::isolated_root& r : found) {
        r.left_sign            = detail::sign_at(factor.coefficients(), r.c, r.e);
        out.push_back({.factor = factor, .root = std::move(r), .point = false, .value = rational {}});
      }
      return out;
    }

    //! \brief The real roots of every irreducible factor of a polynomial as candidates. \param[in] p The polynomial,
    //!        nonzero. \return The candidates.
    //! \param[in] stop Polled in the factorisation and the isolation.
    [[nodiscard]] static constexpr std::vector<candidate> candidates_of_all(const polynomial<integer>& p,
                                                                            stop_flag                  stop = nullptr)
    {
      std::vector<candidate> out;
      for (const polynomial_factor<integer>& part : factor(p, stop).factors) {
        for (candidate& c : candidates(part.factor, stop)) {
          out.push_back(std::move(c));
        }
      }
      return out;
    }

    //! \brief The operations whose result \ref select looks for (a shift is a sum, a scaling a product).
    enum class operation : std::uint8_t
    {
      sum,        //!< `x + y`.
      product,    //!< `x · y`.
      reciprocal, //!< `1 / x`.
      power       //!< `x^y`, `y` a natural number.
    };

    //! \brief A rational to a natural power. \param[in] x The rational. \param[in] k The power. \return `x^k`.
    [[nodiscard]] static constexpr rational power_of(const rational& x,
                                                     std::uint64_t   k)
    {
      return rational {pow(x.numerator(), k), pow(x.denominator(), k)};
    }

    /*!
     * \brief The least closed interval holding `t^k` for every `t` in `[low, high]`, an interval that does not hold 0
     *        inside (a point, or a cell `[c·2^e, (c + 1)·2^e]` of the dyadic grid): the powers of the ends, in their
     *        order, which an even `k` reverses below 0.
     * \param[in] low,high The interval. \param[in] k The power. \return The interval of the powers.
     */
    [[nodiscard]] static constexpr std::pair<rational, rational> power_hull(const rational& low,
                                                                            const rational& high,
                                                                            std::uint64_t   k)
    {
      rational a {power_of(low, k)};
      rational b {power_of(high, k)};
      if ((k & 1U) != 0 || low.sign() >= 0) {
        return {std::move(a), std::move(b)};
      }
      return {std::move(b), std::move(a)};
    }

    /*!
     * \brief An open interval holding `x + y`, `x · y`, `1 / x` or `x^y`, from the operands' intervals (a rational's a
     *        point): the sum of the ends, the extreme products of the ends, the reciprocals of the ends once `x`'s
     *        interval excludes 0, or \ref power_hull (`x` irrational, so strictly inside it).
     * \param[in] op The operation. \param[in,out] x The first operand, refined for a reciprocal until its interval
     *        excludes 0. \param[in] y The second operand (not read for a reciprocal). \return The interval.
     */
    [[nodiscard]] static constexpr std::pair<rational, rational> enclosure(operation             op,
                                                                           real_algebraic&       x,
                                                                           const real_algebraic& y)
    {
      if (op == operation::sum) {
        return {x.lower() + y.lower(), x.upper() + y.upper()};
      }
      if (op == operation::power) {
        return power_hull(x.lower(), x.upper(), y.value_.numerator().to<std::uint64_t>());
      }
      if (op == operation::reciprocal) {
        while (x.lower().sign() * x.upper().sign() <= 0) {
          x.refine();
        }
        return {rational {1} / x.upper(), rational {1} / x.lower()};
      }
      const rational corners[] {x.lower() * y.lower(), x.lower() * y.upper(), x.upper() * y.lower(),
                                x.upper() * y.upper()};
      rational low             {corners[0]};
      rational high            {corners[0]};
      for (const rational& corner : corners) {
        if (corner < low) {
          low = corner;
        }
        if (high < corner) {
          high = corner;
        }
      }
      return {std::move(low), std::move(high)};
    }

    /*!
     * \brief The one candidate that an enclosure of the result meets: those it misses are dropped, the others and the
     *        operands refined, the enclosure tightened, until one is left (the result is one of them, strictly inside
     *        both its interval and the enclosure).
     * \param[in] pool The candidates. \param[in] op The operation. \param[in] x,y The operands.
     * \return The result.
     * \param[in] stop Polled at each round of refinements.
     */
    [[nodiscard]] static constexpr real_algebraic select(std::vector<candidate> pool,
                                                         operation              op,
                                                         real_algebraic         x,
                                                         real_algebraic         y,
                                                         stop_flag              stop = nullptr)
    {
      std::pair<rational, rational> bounds {enclosure(op, x, y)};
      const auto                    keep = [&] {
                                             std::erase_if(pool, [&](const candidate& c) {
                                                             if (c.point) {
                                                               return !(bounds.first < c.value && c.value < bounds.second);
                                                             }
                                                             return !(detail::lower_end(c.root) < bounds.second &&
                                                                      bounds.first < detail::upper_end(c.root));
                                                           });
                                           };
      keep();
      while (pool.size() > 1) {
        algebraical::detail::throw_if_stopped(stop);
        for (candidate& c : pool) {
          if (!c.point) {
            detail::refine(c.factor.coefficients(), c.root);
          }
        }
        x.refine();
        y.refine();
        bounds = enclosure(op, x, y);
        keep();
      }
      return from(std::move(pool.at(0)));
    }

    //! \brief `x + r` for an irrational `x` and a rational `r`: a root of `f(x − r)`. \param[in] x,r The addends.
    //! \return The sum.
    //! \param[in] stop Polled as \ref select polls it.
    [[nodiscard]] static constexpr real_algebraic shifted(const real_algebraic& x,
                                                          const rational&       r,
                                                          stop_flag             stop)
    {
      return select(candidates(detail::substitute(x.minimal_, rational {1}, -r), stop), operation::sum, x,
                    real_algebraic {r}, stop);
    }

    //! \brief `r · x` for an irrational `x` and a rational `r`: a root of `f(x / r)`, or 0. \param[in] x,r The
    //!        factors. \return The product.
    //! \param[in] stop Polled as \ref select polls it.
    [[nodiscard]] static constexpr real_algebraic scaled(const real_algebraic& x,
                                                         const rational&       r,
                                                         stop_flag             stop)
    {
      if (r.is_zero()) {
        return real_algebraic {};
      }
      return select(candidates(detail::substitute(x.minimal_, rational {1} / r, rational {}), stop), operation::product, x,
                    real_algebraic {r}, stop);
    }

    //! \brief The lower end of a candidate's interval, its value when rational. \param[in] c The candidate.
    //! \return It.
    [[nodiscard]] static constexpr rational lower_of(const candidate& c)
    {
      if (c.point) {
        return c.value;
      }
      return detail::lower_end(c.root);
    }

    //! \brief The upper end of a candidate's interval, its value when rational. \param[in] c The candidate.
    //! \return It.
    [[nodiscard]] static constexpr rational upper_of(const candidate& c)
    {
      if (c.point) {
        return c.value;
      }
      return detail::upper_end(c.root);
    }

    /*!
     * \brief `x^k` for a natural `k`: a rational's power; for an irrational, the constant `y^k mod f` when it is
     *        one, else the root of \ref detail::power_polynomial that the interval's powers meet alone.
     * \param[in] x The number. \param[in] k The power. \return `x^k`, with `0^0 = 1`.
     * \param[in] stop Polled at each point and each refinement.
     */
    [[nodiscard]] static constexpr real_algebraic power(const real_algebraic& x,
                                                        std::uint64_t         k,
                                                        stop_flag             stop)
    {
      if (x.is_rational()) {
        return real_algebraic {power_of(x.value_, k)};
      }
      const polynomial<rational> r {detail::power_residue(detail::over_rationals(x.minimal_), k)};
      if (r.degree() == 0) {
        return real_algebraic {r.coefficient(0)};
      }
      return select(candidates(detail::power_polynomial(x.minimal_, r, stop), stop), operation::power, x, real_algebraic {k},
                    stop);
    }

    /*!
     * \brief The real `n`-th root of `x` among the real roots of `f(y^n)`: those whose intervals' `n`-th powers miss
     *        `x`'s interval are dropped (and, for an even `n`, those not positive), the rest and `x` refined until one
     *        is left (`t ↦ t^n` is one-to-one on the reals for an odd `n`, on the positive reals for an even one).
     *        Only an irrational `x` leaves more than one: for a rational `p / q`, `q·y^n − p` has one real root, or two
     *        opposite ones of which the negative goes; and then no candidate is rational (`β^n` would be a rational
     *        root of `x`'s minimal polynomial), so all are refined.
     * \param[in] pool The candidates. \param[in] x The number, nonzero, positive for an even `n`.
     * \param[in] n The degree. \return The root.
     * \param[in] stop Polled at each round of refinements.
     */
    [[nodiscard]] static constexpr real_algebraic root_select(std::vector<candidate> pool,
                                                              real_algebraic         x,
                                                              std::uint64_t          n,
                                                              stop_flag              stop)
    {
      const bool even {(n & 1U) == 0};
      const auto keep = [&] {
                          std::erase_if(pool, [&](const candidate& c) {
                                          const rational high {upper_of(c)};
                                          if (even && !(rational {} < high)) {
                                            return true;
                                          }
                                          const std::pair<rational, rational> image {power_hull(lower_of(c), high, n)};
                                          return image.second < x.lower() || x.upper() < image.first;
                                        });
                        };
      keep();
      while (pool.size() > 1) {
        algebraical::detail::throw_if_stopped(stop);
        for (candidate& c : pool) {
          detail::refine(c.factor.coefficients(), c.root);
        }
        x.refine();
        keep();
      }
      return from(std::move(pool.at(0)));
    }

  public:

    //! \brief A copy. \param[in] other The number.
    constexpr real_algebraic(const real_algebraic& other) = default;

    //! \brief Takes `other`'s value, leaving it zero. Nothing is allocated (which a `noexcept` move could not report):
    //!        `other` keeps an empty polynomial, which reads as the minimal polynomial `x`.
    //! \param[in,out] other The number.
    constexpr real_algebraic(real_algebraic&& other) noexcept
      : minimal_ {std::exchange(other.minimal_, polynomial<integer> {})}
        , value_ {std::move(other.value_)}
        , root_ {std::exchange(other.root_, detail::isolated_root {})}
    {}

    //! \brief A copy. \param[in] other The number. \return This number.
    constexpr real_algebraic& operator=(const real_algebraic& other) = default;

    //! \brief Takes `other`'s value, leaving it zero, without allocating (as the move constructor does).
    //! \param[in,out] other The number. \return This number.
    constexpr real_algebraic& operator=(real_algebraic&& other) noexcept
    {
      if (this != &other) {
        minimal_ = std::exchange(other.minimal_, polynomial<integer> {});
        value_   = std::move(other.value_);
        root_    = std::exchange(other.root_, detail::isolated_root {});
      }
      return *this;
    }

    constexpr ~real_algebraic() = default;

    //! \brief Zero.
    constexpr real_algebraic()
      : minimal_ {integer {}, integer {1}}
    {}

    //! \brief A rational. \param[in] value It.
    constexpr real_algebraic(rational value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number
      : minimal_ {-value.numerator(), value.denominator()}
        , value_ {std::move(value)}
    {}

    //! \brief An integer. \param[in] value It.
    constexpr real_algebraic(const integer& value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions)
      : real_algebraic {rational {value}}
    {}

    //! \brief A built-in integer. \tparam T Its type. \param[in] value It.
    template <builtin_integer T>
    constexpr real_algebraic(T value) // NOLINT(google-explicit-constructor, hicpp-explicit-conversions): a number
      : real_algebraic {rational {value}}
    {}

    /*!
     * \brief The distinct real roots of an integer polynomial, increasing (from its factorisation: a linear factor's
     *        root is rational, the others' are isolated).
     * \param[in] p The polynomial, nonzero. \param[in] stop Polled in the factorisation and the isolation.
     * \return The roots. \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr std::vector<real_algebraic> roots(const polynomial<integer>& p,
                                                                     stop_flag                  stop = nullptr)
    {
      detail::require_nonzero(p.is_zero());
      std::vector<real_algebraic> out;
      for (const polynomial_factor<integer>& part : factor(p, stop).factors) {
        for (candidate& c : candidates(part.factor, stop)) {
          out.push_back(from(std::move(c)));
        }
      }
      std::ranges::sort(out, [](const real_algebraic& a, const real_algebraic& b) { return a < b; });
      return out;
    }

    //! \brief The distinct real roots of a rational polynomial, increasing. \param[in] p The polynomial, nonzero.
    //! \param[in] stop Polled in the factorisation and the isolation. \return The roots.
    //! \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] static constexpr std::vector<real_algebraic> roots(const polynomial<rational>& p,
                                                                     stop_flag                   stop = nullptr)
    {
      detail::require_nonzero(p.is_zero());
      return roots(detail::integer_part(p), stop);
    }

    /*!
     * \brief The number of a minimal polynomial and an isolating interval, as `minimal_polynomial()`, `lower()` and
     *        `upper()` give them (for storage and transport): a linear polynomial's root, or the root of an
     *        irreducible one in the open interval, whose width is a power of two and whose ends are multiples of it,
     *        the polynomial's signs at them opposite.
     * \param[in] minimal The minimal polynomial (irreducible: not checked; its content is divided out).
     *            \param[in] lower,upper The interval.
     * \return The number.
     * \throws std::domain_error when the polynomial is constant, a linear polynomial's root lies outside `[lower,
     *         upper]`, or the interval is not of that form or holds no sign change.
     */
    [[nodiscard]] static constexpr real_algebraic from_interval(const polynomial<integer>& minimal,
                                                                const rational&            lower,
                                                                const rational&            upper)
    {
      if (minimal.degree() < 1) {
        throw std::domain_error {"real_algebraic: a constant minimal polynomial"};
      }
      if (minimal.degree() == 1) {
        const rational root {-minimal.coefficient(0), minimal.coefficient(1)};
        if (root < lower || upper < root) {
          throw std::domain_error {"real_algebraic: the root lies outside the interval"};
        }
        return real_algebraic {root};
      }
      // The width 2^e, and the lower end c·2^e.
      const rational width    {upper - lower};
      const bool     fraction {width.numerator() == integer {1}};
      integer        scale    {width.numerator()};
      if (fraction) {
        scale = width.denominator();
      }
      if (width.sign() <= 0 || (!fraction && width.denominator() != integer {1}) ||
          (scale & (scale - integer {1})) != integer {}) {
        throw std::domain_error {"real_algebraic: an interval not of width 2^e"};
      }
      std::int64_t e {static_cast<std::int64_t>(scale.bit_length()) - 1};
      if (fraction) {
        e = -e;
      }
      const rational start {lower / width};
      if (start.denominator() != integer {1}) {
        throw std::domain_error {"real_algebraic: an interval end not a multiple of its width"};
      }
      const polynomial<integer> f   {detail::positive_leading(primitive_part(minimal))};
      const int                 low {detail::sign_at(f.coefficients(), start.numerator(), e)};
      if (low == 0 || detail::sign_at(f.coefficients(), start.numerator() + integer {1}, e) != -low) {
        throw std::domain_error {"real_algebraic: no sign change on the interval"};
      }
      return real_algebraic {f, detail::isolated_root {.c = start.numerator(), .e = e, .exact = false, .left_sign = low,
                                                       .factor = 0, .grid = 2}};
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

    //! \brief The number as a rational. \return It. \throws std::domain_error when it is irrational.
    [[nodiscard]] constexpr const rational& to_rational() const
    {
      if (!is_rational()) {
        throw std::domain_error {"real_algebraic: not rational"};
      }
      return value_;
    }

    //! \brief The lower end of the isolating interval, dyadic; the number itself when rational. \return It.
    [[nodiscard]] constexpr rational lower() const
    {
      if (is_rational()) {
        return value_;
      }
      return detail::lower_end(root_);
    }

    //! \brief The upper end of the isolating interval, dyadic; the number itself when rational. \return It.
    [[nodiscard]] constexpr rational upper() const
    {
      if (is_rational()) {
        return value_;
      }
      return detail::upper_end(root_);
    }

    //! \brief The sign. \return −1, 0 or 1.
    [[nodiscard]] constexpr int sign() const
    {
      return compare(*this, real_algebraic {});
    }

    /*!
     * \brief A ball of `precision` bits holding the number, within a few units of its last place (exact for a
     *        rational it represents).
     * \param[in] precision The precision, in bits. \param[in] stop Polled at each refinement. \return The ball.
     * \throws std::invalid_argument for a precision of 0 or past `real::max_precision`.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr real::ball to_ball(std::size_t precision,
                                               stop_flag   stop = nullptr) const
    {
      if (is_rational()) {
        return real::ball {value_, precision};
      }
      static_cast<void>(real::detail::checked_precision(precision));
      detail::isolated_root r {root_};
      return detail::enclose(minimal_.coefficients(), r, precision, stop);
    }

    //! \brief The nearest `double` (ties to even). \param[in] stop Polled at each refinement. \return It.
    //! \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr double to_double(stop_flag stop = nullptr) const
    {
      if (is_rational()) {
        return value_.to_double(); // once rounded, subnormals included
      }
      // The ends of ever finer balls round alike once no double boundary lies between them; one never sits on an
      // irrational number.
      std::size_t precision {64};
      real::ball  b         {to_ball(precision, stop)};
      while (b.lower(precision).to_double() != b.upper(precision).to_double()) {
        precision *= 2;
        b          = to_ball(precision, stop);
      }
      return b.lower(precision).to_double();
    }

    /*!
     * \brief The number in text: a rational as `p/q` (or `p`), an irrational in decimal scientific notation
     *        correctly rounded to `digits` significant digits (ties to even never arise).
     * \param[in] digits The significant digits of an irrational, at least 1. \param[in] stop Polled at each
     *            refinement. \return The text.
     * \throws std::invalid_argument when `digits` is 0. \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] constexpr std::string to_string(std::size_t digits = 17,
                                                  stop_flag   stop   = nullptr) const
    {
      if (digits == 0) {
        throw std::invalid_argument {"real_algebraic: at least one digit"};
      }
      if (is_rational()) {
        return value_.to_string();
      }
      std::size_t precision {(digits * 4) + 16};
      real::ball  b         {to_ball(precision, stop)};
      while (b.lower(precision).to_string(digits) != b.upper(precision).to_string(digits)) {
        precision *= 2;
        b          = to_ball(precision, stop);
      }
      return b.lower(precision).to_string(digits);
    }

    /*!
     * \brief The order of two numbers: their intervals refined until they part, or until two roots of one polynomial
     *        have intervals that meet, then they are one root (intervals of the dyadic grid, `[c·2^e, (c + 1)·2^e]`,
     *        are nested or disjoint, so one holds the other's root, and it holds one root alone).
     * \param[in] a,b The numbers. \param[in] stop Polled at each refinement. \return −1, 0 or 1.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] static constexpr int compare(const real_algebraic& a,
                                               const real_algebraic& b,
                                               stop_flag             stop = nullptr)
    {
      if (const std::optional<int> told {order_now(a, b)}) {
        return *told;
      }
      real_algebraic     x {a};
      real_algebraic     y {b};
      std::optional<int> order;
      while (!order.has_value()) {
        detail::throw_if_stopped(stop);
        x.refine();
        y.refine();
        order = order_now(x, y);
      }
      return *order;
    }

    //! \brief Equality, exact. \param[in] a,b The numbers. \return Whether they are equal.
    [[nodiscard]] friend constexpr bool operator==(const real_algebraic& a,
                                                   const real_algebraic& b)
    {
      return compare(a, b) == 0;
    }

    //! \brief The order, exact. \param[in] a,b The numbers. \return Their order.
    [[nodiscard]] friend constexpr std::strong_ordering operator<=>(const real_algebraic& a,
                                                                    const real_algebraic& b)
    {
      return compare(a, b) <=> 0;
    }

    //! \brief The opposite. \return `−x`.
    [[nodiscard]] constexpr real_algebraic operator-() const
    {
      if (is_rational()) {
        return real_algebraic {-value_};
      }
      // f(−x), made primitive with a positive leading coefficient; the interval mirrored.
      std::vector<integer> c {minimal_.coefficients()};
      for (std::size_t i {1}; i < c.size(); i += 2) {
        c[i] = -c[i];
      }
      polynomial<integer>   mirrored {detail::positive_leading(polynomial<integer> {std::move(c)})};
      detail::isolated_root r        {root_};
      r.c         = -(r.c + integer {1});
      r.left_sign = detail::sign_at(mirrored.coefficients(), r.c, r.e);
      return real_algebraic {std::move(mirrored), std::move(r)};
    }

    //! \brief The reciprocal. \param[in] stop Polled as \ref sum polls it. \return `1 / x`.
    //! \throws algebraical::division_by_zero when `x` is zero. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] constexpr real_algebraic reciprocal(stop_flag stop = nullptr) const
    {
      if (is_rational()) {
        return real_algebraic {rational {1} / value_};
      }
      // x^n f(1 / x), irreducible; 1 / (l, u) once the interval excludes 0.
      std::vector<integer> c {minimal_.coefficients()};
      std::ranges::reverse(c);
      return select(candidates(detail::positive_leading(polynomial<integer> {std::move(c)}), stop), operation::reciprocal,
                    *this, real_algebraic {}, stop);
    }

    //! \brief The sum. \param[in] a,b The addends. \param[in] stop Polled at each point of the resultants, in the
    //! factorisation and the isolation of their roots, and at each refinement. \return `a + b`.
    //! \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] friend constexpr real_algebraic sum(const real_algebraic& a,
                                                      const real_algebraic& b,
                                                      stop_flag             stop)
    {
      if (a.is_rational() && b.is_rational()) {
        return real_algebraic {a.value_ + b.value_};
      }
      if (a.is_rational()) {
        return shifted(b, a.value_, stop);
      }
      if (b.is_rational()) {
        return shifted(a, b.value_, stop);
      }
      return select(candidates_of_all(detail::sum_polynomial(a.minimal_, b.minimal_, stop), stop), operation::sum, a, b,
                    stop);
    }

    //! \brief The sum. \param[in] a,b The addends. \return `a + b`.
    [[nodiscard]] friend constexpr real_algebraic operator+(const real_algebraic& a,
                                                            const real_algebraic& b)
    {
      return sum(a, b, nullptr);
    }

    //! \brief The difference. \param[in] a,b The operands. \return `a − b`.
    [[nodiscard]] friend constexpr real_algebraic operator-(const real_algebraic& a,
                                                            const real_algebraic& b)
    {
      return a + (-b);
    }

    //! \brief The product. \param[in] a,b The factors. \param[in] stop Polled as \ref sum polls it.
    //! \return `a · b`. \throws algebraical::stopped when `stop` is set.
    [[nodiscard]] friend constexpr real_algebraic product(const real_algebraic& a,
                                                          const real_algebraic& b,
                                                          stop_flag             stop)
    {
      if (a.is_rational() && b.is_rational()) {
        return real_algebraic {a.value_ * b.value_};
      }
      if (a.is_rational()) {
        return scaled(b, a.value_, stop);
      }
      if (b.is_rational()) {
        return scaled(a, b.value_, stop);
      }
      return select(candidates_of_all(detail::product_polynomial(a.minimal_, b.minimal_, stop), stop), operation::product,
                    a, b, stop);
    }

    //! \brief The product. \param[in] a,b The factors. \return `a · b`.
    [[nodiscard]] friend constexpr real_algebraic operator*(const real_algebraic& a,
                                                            const real_algebraic& b)
    {
      return product(a, b, nullptr);
    }

    /*!
     * \brief An integer power. \param[in] x The base. \param[in] k The exponent; `0^0` is 1.
     * \param[in] stop Polled as \ref sum polls it.
     * \return `x^k`, by `y^|k| mod f` and a resultant (the reciprocal's for a negative `k`).
     * \throws algebraical::division_by_zero when `x` is zero and `k` negative.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr real_algebraic pow(const real_algebraic& x,
                                                      std::int64_t          k,
                                                      stop_flag             stop = nullptr)
    {
      if (k < 0) {
        return power(x.reciprocal(stop), 0U - static_cast<std::uint64_t>(k), stop);
      }
      return power(x, static_cast<std::uint64_t>(k), stop);
    }

    /*!
     * \brief The real `n`-th root: for an odd `n` the one real root of `y^n = x`, for an even `n` the nonnegative
     *        one; a root of `f(y^n)`, `f` the minimal polynomial, whose factors give the candidates.
     * \param[in] x The number. \param[in] n The degree, at least 1. \param[in] stop Polled as \ref sum polls it. \return `x^(1/n)`.
     * \throws std::domain_error when `n` is 0, or `n` even and `x` negative.
     * \throws std::length_error when `f(y^n)` has more coefficients than a `std::vector` can hold.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr real_algebraic root(const real_algebraic& x,
                                                       std::uint64_t         n,
                                                       stop_flag             stop = nullptr)
    {
      if (n == 0) {
        throw std::domain_error {"real_algebraic: a root of degree 0"};
      }
      const int s {x.sign()};
      if ((n & 1U) == 0 && s < 0) {
        throw std::domain_error {"real_algebraic: an even root of a negative number"};
      }
      if (s == 0) {
        return real_algebraic {};
      }
      const polynomial<integer> f {x.minimal_polynomial()};
      const auto                d {static_cast<std::uint64_t>(f.degree())};
      std::vector<integer>      c;
      if (n > (c.max_size() - 1) / d) {
        throw std::length_error {"real_algebraic: a root of too high a degree"};
      }
      c.resize(static_cast<std::size_t>(d * n) + 1);
      for (std::uint64_t i {0}; i <= d; ++i) {
        c[static_cast<std::size_t>(i * n)] = f.coefficient(static_cast<std::size_t>(i));
      }
      return root_select(candidates_of_all(polynomial<integer> {std::move(c)}, stop), x, n, stop);
    }

    /*!
     * \brief A rational power, `(x^(1/q))^p` for `e = p / q` in lowest terms.
     * \param[in] x The base. \param[in] e The exponent. \param[in] stop Polled as \ref sum polls it. \return `x^e`.
     * \throws std::domain_error when `q` is even and `x` negative. \throws algebraical::division_by_zero when `x`
     *         is zero and `e` negative. \throws std::out_of_range when `p` or `q` does not fit 64 bits.
     * \throws algebraical::stopped when `stop` is set.
     */
    [[nodiscard]] friend constexpr real_algebraic pow(const real_algebraic& x,
                                                      const rational&       e,
                                                      stop_flag             stop = nullptr)
    {
      return pow(root(x, e.denominator().to<std::uint64_t>(), stop), e.numerator().to<std::int64_t>(), stop);
    }

    //! \brief The quotient. \param[in] a,b The operands. \return `a / b`.
    //! \throws algebraical::division_by_zero when `b` is zero.
    [[nodiscard]] friend constexpr real_algebraic operator/(const real_algebraic& a,
                                                            const real_algebraic& b)
    {
      return a * b.reciprocal();
    }

  private:

    friend constexpr std::optional<int> detail::compare_within(const real_algebraic& a,
                                                               const real_algebraic& b,
                                                               std::size_t           refinements);

    /*!
     * \brief The order of two numbers if their intervals tell it as they stand: apart, or two roots of one polynomial
     *        whose intervals meet (\ref compare).
     * \param[in] x,y The numbers. \return −1, 0 or 1; nothing when the intervals meet and the polynomials differ.
     */
    [[nodiscard]] static constexpr std::optional<int> order_now(const real_algebraic& x,
                                                                const real_algebraic& y)
    {
      if (x.is_rational() && y.is_rational()) {
        return static_cast<int>(y.value_ < x.value_) - static_cast<int>(x.value_ < y.value_);
      }
      if (x.upper() <= y.lower()) {
        return -1;
      }
      if (y.upper() <= x.lower()) {
        return 1;
      }
      if (x.minimal_ == y.minimal_) {
        return 0;
      }
      return std::nullopt;
    }

    //! \brief Halves (or better) an irrational number's interval. A rational is left as it is.
    constexpr void refine()
    {
      if (!is_rational()) {
        detail::refine(minimal_.coefficients(), root_);
      }
    }

    polynomial<integer>   minimal_;  //!< The minimal polynomial; empty (read as `x`) in a moved-from number.
    rational              value_;    //!< The number, when rational.
    detail::isolated_root root_  {}; //!< The isolating interval, when irrational.
  };

  namespace detail {

    /*!
     * \brief The order of two real algebraic numbers if at most `refinements` refinements of their intervals tell it
     *        (\ref real_algebraic::compare without a bound): a caller that may wait no longer, or would start a thread
     *        for a long comparison, tries this first.
     * \param[in] a,b The numbers. \param[in] refinements The most refinements of each interval.
     * \return −1, 0 or 1; nothing when they do not tell it.
     */
    [[nodiscard]] constexpr std::optional<int> compare_within(const real_algebraic& a,
                                                              const real_algebraic& b,
                                                              std::size_t           refinements)
    {
      std::optional<int> order {real_algebraic::order_now(a, b)};
      if (order.has_value() || refinements == 0) {
        return order;
      }
      real_algebraic x {a};
      real_algebraic y {b};
      for (std::size_t done {0}; done < refinements && !order.has_value(); ++done) {
        x.refine();
        y.refine();
        order = real_algebraic::order_now(x, y);
      }
      return order;
    }
  } // namespace detail
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_ALGEBRAIC_HPP
