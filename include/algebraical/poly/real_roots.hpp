/*!
 * \file algebraical/poly/real_roots.hpp
 * \brief The real roots of a polynomial over the integers or the rationals: isolated in disjoint intervals with
 *        dyadic endpoints by Descartes's rule of signs on bisected intervals (the method of Vincent, Collins and
 *        Akritas), each part of the square-free decomposition apart, then refined by bisection to a
 *        \ref algebraical::real::ball "ball" of any precision.
 */
#ifndef ALGEBRAICAL_POLY_REAL_ROOTS_HPP
#define ALGEBRAICAL_POLY_REAL_ROOTS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "../real/ball.hpp"
#include "factor.hpp"
#include "polynomial.hpp"
#include "roots.hpp"

namespace algebraical {

  /*!
   * \brief A real root isolated: the open interval `(lower, upper)` holds it and no other root, or `lower == upper` is
   *        the root itself.
   */
  struct real_root_interval
  {
    rational      lower;        //!< The lower end, dyadic.
    rational      upper;        //!< The upper end, dyadic; `lower` itself for a root found exactly.
    std::uint64_t multiplicity; //!< The root's multiplicity, positive.

    //! \brief Equality of the three members. \return Whether they are equal.
    [[nodiscard]] constexpr bool operator==(const real_root_interval& other) const = default;
  };

  //! \brief A real root enclosed in a ball, and its multiplicity.
  struct real_root
  {
    real::ball    value;        //!< A ball that holds the root.
    std::uint64_t multiplicity; //!< The root's multiplicity, positive.
  };

  namespace detail {

    //! \brief The coefficients of a polynomial over the integers, the constant first, as the isolation works on them.
    using integer_coefficients = std::vector<integer>;

    /*!
     * \brief A root of one square-free factor in `[c·2^e, (c + 1)·2^e]`, the open interval holding it alone, or at
     *        `c·2^e` exactly.
     */
    struct isolated_root
    {
      integer       c;         //!< The lower end's numerator.
      std::int64_t  e;         //!< The ends' exponent.
      bool          exact;     //!< Whether the root is `c·2^e`.
      int           left_sign; //!< The factor's sign between the lower end and the root (not read when exact).
      std::size_t   factor;    //!< The index of the factor in the square-free decomposition.
      std::size_t   grid;      //!< `j` of the refinement's grid of `2^j` cells, squared on a good guess.
    };

    //! \brief `m · 2^e` as a rational. \param[in] m The numerator. \param[in] e The exponent. \return It.
    [[nodiscard]] constexpr rational dyadic(const integer& m,
                                            std::int64_t   e)
    {
      if (e >= 0) {
        return rational {m << static_cast<std::size_t>(e)};
      }
      return rational {m, integer {1} << static_cast<std::size_t>(-e)};
    }

    //! \brief The lower end of an isolated root. \param[in] r The root. \return It.
    [[nodiscard]] constexpr rational lower_end(const isolated_root& r)
    {
      return dyadic(r.c, r.e);
    }

    //! \brief The upper end of an isolated root. \param[in] r The root. \return It, the lower end when exact.
    [[nodiscard]] constexpr rational upper_end(const isolated_root& r)
    {
      if (r.exact) {
        return dyadic(r.c, r.e);
      }
      return dyadic(r.c + integer {1}, r.e);
    }

    /*!
     * \brief The value `f(c·2^e)`, exactly, scaled by `2^(d·n)` for a negative exponent `e = −d` (so that values at
     *        one exponent compare): Horner's rule on `2^(d·n) f(c / 2^d)`.
     * \param[in] f The coefficients, of degree at least 0. \param[in] c,e The point `c·2^e`.
     * \return The value, scaled.
     */
    [[nodiscard]] constexpr integer value_at(const integer_coefficients& f,
                                             const integer&              c,
                                             std::int64_t                e)
    {
      const std::size_t n     {f.size() - 1};
      integer           value {f[n]};
      if (e >= 0) {
        const integer x {c << static_cast<std::size_t>(e)};
        for (std::size_t i {n}; i > 0; --i) {
          value = value * x + f[i - 1];
        }
        return value;
      }
      const auto d {static_cast<std::size_t>(-e)};
      for (std::size_t i {n}; i > 0; --i) {
        value = value * c + (f[i - 1] << (d * (n - i + 1)));
      }
      return value;
    }

    //! \brief The sign of `f(c·2^e)`. \param[in] f The coefficients, of degree at least 0. \param[in] c,e The point
    //!        `c·2^e`. \return −1, 0 or 1.
    [[nodiscard]] constexpr int sign_at(const integer_coefficients& f,
                                        const integer&              c,
                                        std::int64_t                e)
    {
      return value_at(f, c, e).sign();
    }

    /*!
     * \brief The number of sign changes of a sequence, its zeros skipped, counted up to 2.
     * \param[in] a The sequence. \return 0, 1 or 2 (2 for two or more).
     */
    [[nodiscard]] constexpr std::size_t sign_variations(const integer_coefficients& a)
    {
      std::size_t count {0};
      int         last  {0};
      for (const integer& coefficient : a) {
        const int sign {coefficient.sign()};
        if (sign != 0) {
          if (last != 0 && sign != last) {
            ++count;
          }
          last = sign;
        }
      }
      return std::min(count, std::size_t {2});
    }

    //! \brief `q(x + 1)` in place, by the classic `n²/2` additions. \param[in,out] a The coefficients of `q`.
    constexpr void taylor_shift(integer_coefficients& a)
    {
      const std::size_t size {a.size()};
      for (std::size_t i {0}; i + 1 < size; ++i) {
        for (std::size_t j {size - 1}; j > i; --j) {
          a[j - 1] += a[j];
        }
      }
    }

    /*!
     * \brief Descartes's bound on the roots of `q` in `(0, 1)`: the sign changes of `(x + 1)^n q(1 / (x + 1))`, which
     *        is the exact count when 0 or 1.
     * \param[in] q The coefficients. \return 0, 1 or 2 (2 for two or more changes).
     */
    [[nodiscard]] constexpr std::size_t descartes_bound(const integer_coefficients& q)
    {
      integer_coefficients reversed(q.rbegin(), q.rend());
      taylor_shift(reversed);
      return sign_variations(reversed);
    }

    /*!
     * \brief The roots in `(0, 1)` of a polynomial without a root at 0 or 1, as intervals `[c / 2^k, (c + 1) / 2^k]`
     *        or exact midpoints: Descartes's bound on each interval, halved while it exceeds 1. Each node keeps
     *        `2^(k·n) q((x + c) / 2^k)`, divided by `x` when an exact root was found at its lower end.
     * \param[in] q The coefficients. \param[in] scale The exponent `K` of the bound `2^K` the unit interval stands
     *        for. \param[in] negative Whether the unit interval stands for `(−2^K, 0)`.
     * \param[in] factor The factor's index. \param[out] out Receives the roots, in `(−2^K, 2^K)`.
     */
    constexpr void isolate_unit(integer_coefficients        q,
                                std::int64_t                scale,
                                bool                        negative,
                                std::size_t                 factor,
                                std::vector<isolated_root>& out)
    {
      struct node
      {
        integer_coefficients q;
        integer              c;
        std::int64_t         k;
      };

      std::vector<node> pending;
      pending.push_back({.q = std::move(q), .c = integer {}, .k = 0});
      while (!pending.empty()) {
        node current            {std::move(pending.back())};
        pending.pop_back();
        const std::size_t count {descartes_bound(current.q)};
        if (count == 1) {
          // [c, c + 1]·2^(K − k), or its mirror [−(c + 1), −c]·2^(K − k).
          integer c {std::move(current.c)};
          if (negative) {
            c = -(c + integer {1});
          }
          out.push_back({.c = std::move(c), .e = scale - current.k, .exact = false, .left_sign = 0, .factor = factor, .grid = 2});
        }
        else if (count > 1) {
          const std::size_t    n    {current.q.size() - 1};
          integer_coefficients left {std::move(current.q)};
          for (std::size_t i {0}; i < n; ++i) {
            left[i] <<= n - i;
          }
          integer_coefficients right {left};
          taylor_shift(right);
          const integer twice        {current.c << 1U};
          if (right.front().is_zero()) {
            integer middle {twice + integer {1}};
            if (negative) {
              middle = -middle;
            }
            out.push_back({.c      = std::move(middle), .e = scale - current.k - 1, .exact = true, .left_sign = 0,
                           .factor = factor, .grid = 2});
            right.erase(right.begin());
          }
          pending.push_back({.q = std::move(right), .c = twice + integer {1}, .k = current.k + 1});
          pending.push_back({.q = std::move(left), .c = twice, .k = current.k + 1});
        }
      }
    }

    /*!
     * \brief The roots of a square-free factor: 0 when it divides, then the positive and the negative ones, in
     *        `(−2^K, 2^K)` for Cauchy's bound `1 + max |a_i| / |a_n| ≤ 2^K`.
     * \param[in] f The factor's coefficients, square-free, of degree at least 1. \param[in] factor Its index.
     * \param[out] out Receives the roots.
     */
    constexpr void isolate_square_free(integer_coefficients        f,
                                       std::size_t                 factor,
                                       std::vector<isolated_root>& out)
    {
      if (f.front().is_zero()) {
        out.push_back({.c = integer {}, .e = 0, .exact = true, .left_sign = 0, .factor = factor, .grid = 2});
        f.erase(f.begin());
      }
      const std::size_t n {f.size() - 1};
      if (n == 0) {
        return;
      }
      std::size_t largest {0};
      for (std::size_t i {0}; i < n; ++i) {
        largest = std::max(largest, f[i].bit_length());
      }
      const auto           excess {static_cast<std::int64_t>(largest) - static_cast<std::int64_t>(f[n].bit_length()) + 1};
      const auto           scale  {std::max(excess, std::int64_t {0}) + 1};
      const auto           shift  {static_cast<std::size_t>(scale)};
      integer_coefficients positive(f.size());
      integer_coefficients negative(f.size());
      for (std::size_t i {0}; i <= n; ++i) {
        positive[i] = f[i] << (shift * i);
        negative[i] = positive[i];
        if (i % 2U != 0U) {
          negative[i] = -negative[i];
        }
      }
      isolate_unit(std::move(positive), scale, false, factor, out);
      isolate_unit(std::move(negative), scale, true, factor, out);
    }

    //! \brief Halves an isolated root's interval toward the root, or lands on it. \param[in] f Its factor.
    //! \param[in,out] r The root, not exact.
    constexpr void bisect(const integer_coefficients& f,
                          isolated_root&              r)
    {
      integer      middle {(r.c << 1U) + integer {1}};
      const int    sign   {sign_at(f, middle, r.e - 1)};
      r.e -= 1;
      if (sign == 0) {
        r.c     = std::move(middle);
        r.exact = true;
      }
      else if (sign == r.left_sign) {
        r.c = std::move(middle);
      }
      else {
        r.c <<= 1U;
      }
    }

    //! \brief The order of isolated roots: by lower end, a point before an interval that starts there (two points
    //!        never share it, the roots being distinct). \param[in] a,b The roots. \return Whether `a` comes first.
    [[nodiscard]] constexpr bool before(const isolated_root& a,
                                        const isolated_root& b)
    {
      const rational low   {lower_end(a)};
      const rational other {lower_end(b)};
      return low < other || (low == other && a.exact);
    }

    /*!
     * \brief One step of Abbott's quadratic interval refinement: the secant through the ends guesses the cell of a
     *        grid of `N = 2^j` cells that holds the root; when the signs at the cell's ends confirm it, the interval
     *        shrinks to it and `N` is squared, otherwise `N` is square-rooted and the interval bisected.
     * \param[in] f The root's factor. \param[in,out] r The root, not exact.
     */
    constexpr void refine(const integer_coefficients& f,
                          isolated_root&              r)
    {
      const integer low         {value_at(f, r.c, r.e)};
      const integer high        {value_at(f, r.c + integer {1}, r.e)};
      integer       numerator   {low << r.grid};
      integer       denominator {low - high};
      if (denominator.is_negative()) {
        numerator   = -numerator;
        denominator = -denominator;
      }
      // Both ends roots of the factor (around this root, between two others): no secant.
      if (!denominator.is_zero()) {
        const integer      cells {integer {1} << r.grid};
        const integer      base  {r.c << r.grid};
        const std::int64_t e     {r.e - static_cast<std::int64_t>(r.grid)};
        // The nearest grid point to the secant's root, kept inside so that both its neighbours are grid points.
        integer k                {((numerator << 1U) + denominator) / (denominator << 1U)};
        if (k.is_zero()) {
          k = integer {1};
        }
        else if (k == cells) {
          k -= integer {1};
        }
        // The factor's sign at grid point i: the ends' are known, and an end may be another root.
        const auto sign = [&](const integer& i) {
                            if (i.is_zero()) {
                              return r.left_sign;
                            }
                            if (i == cells) {
                              return -r.left_sign;
                            }
                            return sign_at(f, base + i, e);
                          };
        const int at  {sign(k)};
        // The root lies above k when the sign there is the lower end's: then in (k, k + 1) unless k + 1 has it too.
        integer other {k};
        if (at == r.left_sign) {
          other += integer {1};
        }
        else {
          other -= integer {1};
        }
        const int     beyond {sign(other)};
        if (at == 0 || beyond == 0 || beyond != at) {
          r.e    = e;
          r.grid = std::min(2 * r.grid, std::size_t {1} << 20U);
          if (at == 0) {
            r.c     = base + k;
            r.exact = true;
          }
          else if (beyond == 0) {
            r.c     = base + other;
            r.exact = true;
          }
          else if (other < k) {
            r.c = base + other;
          }
          else {
            r.c = base + k;
          }
          return;
        }
      }
      r.grid = std::max(r.grid / 2, std::size_t {1});
      bisect(f, r);
    }

    /*!
     * \brief The real roots of every part of the square-free decomposition, isolated and pairwise disjoint,
     *        increasing.
     * \param[in] parts The parts' coefficients. \return The roots.
     */
    [[nodiscard]] constexpr std::vector<isolated_root> isolate_all(const std::vector<integer_coefficients>& parts)
    {
      std::vector<isolated_root> roots;
      for (std::size_t i {0}; i < parts.size(); ++i) {
        isolate_square_free(parts[i], i, roots);
      }
      for (isolated_root& r : roots) {
        if (!r.exact) {
          // The sign just above the lower end: the factor's there, or its derivative's where the end is a root.
          const integer_coefficients& f {parts[r.factor]};
          r.left_sign = sign_at(f, r.c, r.e);
          if (r.left_sign == 0) {
            integer_coefficients slope(f.size() - 1);
            for (std::size_t i {1}; i < f.size(); ++i) {
              slope[i - 1] = f[i] * integer {static_cast<std::uint64_t>(i)};
            }
            r.left_sign = sign_at(slope, r.c, r.e);
          }
        }
      }
      // Roots of different parts are distinct, so bisecting the intervals that meet ends. In this order a later root
      // whose lower end lies below an earlier one's upper end meets it: the earlier is an open interval (a point's
      // upper end is its lower end), and the later starts inside it, or at its lower end as an open interval too.
      bool separated {false};
      while (!separated) {
        std::ranges::sort(roots, before);
        separated = true;
        for (std::size_t i {0}; i < roots.size(); ++i) {
          for (std::size_t j {i + 1}; j < roots.size() && lower_end(roots[j]) < upper_end(roots[i]); ++j) {
            bisect(parts[roots[i].factor], roots[i]);
            if (!roots[j].exact) {
              bisect(parts[roots[j].factor], roots[j]);
            }
            separated = false;
          }
        }
      }
      return roots;
    }

    //! \brief The parts of the square-free decomposition, as coefficients, and their multiplicities.
    struct square_free_parts
    {
      std::vector<integer_coefficients> parts;          //!< Each part's coefficients.
      std::vector<std::uint64_t>        multiplicities; //!< Each part's multiplicity.
    };

    //! \brief The parts of an integer polynomial's square-free decomposition. \param[in] p The polynomial, nonzero.
    //! \return Them.
    [[nodiscard]] constexpr square_free_parts square_free_coefficients(const polynomial<integer>& p)
    {
      square_free_parts out;
      for (const polynomial_factor<integer>& part : square_free_decomposition(p).factors) {
        out.parts.push_back(part.factor.coefficients());
        out.multiplicities.push_back(part.multiplicity);
      }
      return out;
    }

    //! \brief The isolating intervals of an integer polynomial's real roots. \param[in] p The polynomial, nonzero.
    //! \return The intervals, increasing.
    [[nodiscard]] constexpr std::vector<real_root_interval> root_intervals(const polynomial<integer>& p)
    {
      const square_free_parts          decomposition {square_free_coefficients(p)};
      std::vector<real_root_interval>  out;
      for (const isolated_root& r : isolate_all(decomposition.parts)) {
        out.push_back({.lower        = lower_end(r), .upper = upper_end(r),
                       .multiplicity = decomposition.multiplicities[r.factor]});
      }
      return out;
    }

    /*!
     * \brief A ball of `p` bits around an isolated root: its interval refined (Abbott's quadratic refinement) until it
     *        excludes 0 and its half-width is at most `2^(−p − 2)` of the root's magnitude, the midpoint then rounded
     *        to `p` bits.
     * \param[in] f The root's factor. \param[in,out] r The root, refined. \param[in] precision `p`.
     * \return The ball.
     */
    [[nodiscard]] constexpr real::ball enclose(const integer_coefficients& f,
                                               isolated_root&              r,
                                               std::size_t                 precision)
    {
      while (!r.exact) {
        // The end nearer 0, c·2^e for a positive interval and (c + 1)·2^e for a negative one, at least
        // 2^(p + 1) times the width 2^e.
        integer near {r.c};
        if (near.is_negative()) {
          near = -(near + integer {1});
        }
        if (near.bit_length() >= precision + 2) {
          const real::ball middle {dyadic((r.c << 1U) + integer {1}, r.e - 1), precision};
          const real::ball half   {real::bigfloat {}, real::bigfloat::from_parts(integer {1}, r.e - 1,
                                                                                 real::radius_precision)};
          return add(middle, half, precision);
        }
        refine(f, r);
      }
      return real::ball {dyadic(r.c, r.e), precision};
    }

    //! \brief Whether a ball lies wholly below another, exactly. \param[in] a,b The balls, finite.
    //! \return Whether `a`'s upper end is below `b`'s lower end.
    [[nodiscard]] constexpr bool below(const real::ball& a,
                                       const real::ball& b)
    {
      return a.midpoint().to_rational() + a.radius().to_rational() <
             b.midpoint().to_rational() - b.radius().to_rational();
    }

    /*!
     * \brief The balls of an integer polynomial's real roots, of `p` bits at least: two balls that meet both take
     *        twice the bits until they part, so that each holds its root alone.
     * \param[in] p The polynomial, nonzero. \param[in] precision `p`. \return The roots, increasing.
     */
    [[nodiscard]] constexpr std::vector<real_root> root_balls(const polynomial<integer>& p,
                                                              std::size_t                precision)
    {
      static_cast<void>(real::detail::checked_precision(precision)); // even without a root to enclose
      const square_free_parts    decomposition {square_free_coefficients(p)};
      std::vector<isolated_root> roots         {isolate_all(decomposition.parts)};
      std::vector<std::size_t>   bits(roots.size(), precision);
      std::vector<real_root>     out;
      out.reserve(roots.size());
      for (isolated_root& r : roots) {
        out.push_back({.value        = enclose(decomposition.parts[r.factor], r, precision),
                       .multiplicity = decomposition.multiplicities[r.factor]});
      }
      bool parted {false};
      while (!parted) {
        parted = true;
        for (std::size_t i {0}; i + 1 < out.size(); ++i) {
          if (!below(out[i].value, out[i + 1].value)) {
            for (const std::size_t k : {i, i + 1}) {
              bits[k]      = std::min(2 * bits[k], real::max_precision);
              out[k].value = enclose(decomposition.parts[roots[k].factor], roots[k], bits[k]);
            }
            parted = false;
          }
        }
      }
      return out;
    }
  } // namespace detail

  /*!
   * \brief The real roots of an integer polynomial, isolated: increasing, pairwise disjoint intervals with dyadic
   *        ends, each holding one root, with its multiplicity.
   * \param[in] p The polynomial, nonzero.
   * \return The intervals, one per distinct real root, increasing.
   * \throws std::domain_error when the polynomial is zero.
   */
  [[nodiscard]] constexpr std::vector<real_root_interval> real_root_intervals(const polynomial<integer>& p)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_intervals(p);
  }

  /*!
   * \brief The real roots of a rational polynomial, isolated (those of its primitive part over the integers).
   * \param[in] p The polynomial, nonzero.
   * \return The intervals, one per distinct real root, increasing.
   * \throws std::domain_error when the polynomial is zero.
   */
  [[nodiscard]] constexpr std::vector<real_root_interval> real_root_intervals(const polynomial<rational>& p)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_intervals(detail::integer_part(p));
  }

  /*!
   * \brief The real roots of an integer polynomial, each in a ball of `precision` bits whose radius is within a few
   *        units of the midpoint's last place (exact for a root found exactly and representable), with its
   *        multiplicity. Roots closer together than `precision` bits resolve get balls of more bits, as many as
   *        part them.
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' least precision, in bits.
   * \return The roots, increasing; the balls pairwise disjoint, each holding one root.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`.
   */
  [[nodiscard]] constexpr std::vector<real_root> real_roots(const polynomial<integer>& p,
                                                            std::size_t                precision)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_balls(p, precision);
  }

  /*!
   * \brief The real roots of a rational polynomial, each in a ball of `precision` bits or more, with its
   *        multiplicity (those of its primitive part over the integers).
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' least precision, in bits.
   * \return The roots, increasing; the balls pairwise disjoint, each holding one root.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`.
   */
  [[nodiscard]] constexpr std::vector<real_root> real_roots(const polynomial<rational>& p,
                                                            std::size_t                 precision)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_balls(detail::integer_part(p), precision);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_REAL_ROOTS_HPP
