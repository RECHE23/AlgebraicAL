/*!
 * \file algebraical/poly/real_roots.hpp
 * \brief The real roots of a polynomial over the integers or the rationals: isolated in disjoint intervals with
 *        dyadic endpoints by continued fractions and Descartes's rule of signs (the method of Vincent, Akritas and
 *        Strzeboński), each part of the square-free decomposition apart, then refined to a
 *        \ref algebraical::real::ball "ball" of any precision.
 */
#ifndef ALGEBRAICAL_POLY_REAL_ROOTS_HPP
#define ALGEBRAICAL_POLY_REAL_ROOTS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

#include "../core/stop.hpp"
#include "../integer/value.hpp"
#include "../rational/functions.hpp"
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

    //! \brief A value of a run of coefficients and the power of the point over that run.
    struct partial_value
    {
      integer value; //!< `Σ f_i x^(i − from) 2^(d (to − 1 − i))` over the run `[from, to)`.
      integer power; //!< `x^(to − from)`, when asked for.
    };

    //! \brief The runs evaluated by Horner's rule; longer ones are split.
    inline constexpr std::size_t horner_run {16};

    /*!
     * \brief The value of the run `[from, to)` of `f` at `x / 2^d`, scaled by `2^(d (to − from − 1))`: Horner's rule on
     *        a short run; a long one splits in halves, `low · 2^(d · |high|) + x^|low| · high`, so the products are
     *        balanced and the fast multiplications apply (Horner's rule multiplies a value of `n·d` bits by `x` `n`
     *        times, `O(n² d²)`).
     * \param[in] f The coefficients. \param[in] x The point's numerator. \param[in] d The point's exponent, `−e`.
     * \param[in] from,to The run, nonempty. \param[in] power Whether its power is needed (the last run's is not).
     * \return Its value, and its power when needed.
     */
    [[nodiscard]] constexpr partial_value run_value(const integer_coefficients& f,
                                                    const integer&              x,
                                                    std::size_t                 d,
                                                    std::size_t                 from,
                                                    std::size_t                 to,
                                                    bool                        power)
    {
      if (to - from <= horner_run) {
        partial_value out {.value = f[to - 1], .power = {}};
        for (std::size_t i {to - 1}; i > from; --i) {
          out.value = (out.value * x) + (f[i - 1] << (d * (to - i)));
        }
        if (power) {
          out.power = pow(x, static_cast<std::uint64_t>(to - from));
        }
        return out;
      }
      const std::size_t   middle {from + ((to - from) / 2)};
      const partial_value low    {run_value(f, x, d, from, middle, true)};
      const partial_value high   {run_value(f, x, d, middle, to, power)};
      partial_value       out    {.value = (low.value << (d * (to - middle))) + (low.power * high.value), .power = {}};
      if (power) {
        out.power = low.power * high.power;
      }
      return out;
    }

    /*!
     * \brief The value `f(c·2^e)`, exactly, scaled by `2^(d·n)` for a negative exponent `e = −d` (so that values at
     *        one exponent compare), by \ref run_value.
     * \param[in] f The coefficients, of degree at least 0. \param[in] c,e The point `c·2^e`.
     * \return The value, scaled.
     */
    [[nodiscard]] constexpr integer value_at(const integer_coefficients& f,
                                             const integer&              c,
                                             std::int64_t                e)
    {
      if (e >= 0) {
        return run_value(f, c << static_cast<std::size_t>(e), 0, 0, f.size(), false).value;
      }
      return run_value(f, c, static_cast<std::size_t>(-e), 0, f.size(), false).value;
    }

    /*!
     * \brief The sign of `f(c·2^−s)` from Horner's rule in fixed point, `P` bits after the point, each product
     *        rounded down, with a bound on the accumulated error in units of `2^−P`: `E' = ⌈E |c| 2^−s⌉ + 1`.
     * \param[in] f The coefficients, of degree at least 0. \param[in] c,s The point `c·2^−s`, `s > 0`.
     * \param[in] precision `P`. \return −1 or 1 when the value lies farther from 0 than the bound, 0 otherwise.
     */
    [[nodiscard]] constexpr int fixed_sign(const integer_coefficients& f,
                                           const integer&              c,
                                           std::size_t                 s,
                                           std::size_t                 precision)
    {
      const integer size  {abs(c)};
      integer       value {f.back() << precision};
      integer       error {};
      for (std::size_t k {f.size() - 1}; k > 0; --k) {
        value = ((value * c) >> s) + (f[k - 1] << precision);
        error = (((error * size) + ((integer {1} << s) - integer {1})) >> s) + integer {1};
      }
      if (error < abs(value)) {
        return value.sign();
      }
      return 0;
    }

    /*!
     * \brief The sign of `f(c·2^e)`: at a fractional point, first in fixed point (\ref fixed_sign) with twice the
     *        bits until it decides or would cost as much as the exact value, which then decides (a root at the point
     *        included).
     * \param[in] f The coefficients, of degree at least 0. \param[in] c,e The point `c·2^e`. \return −1, 0 or 1.
     */
    [[nodiscard]] constexpr int sign_at(const integer_coefficients& f,
                                        const integer&              c,
                                        std::int64_t                e)
    {
      if (e < 0) {
        const auto        shift {static_cast<std::size_t>(-e)};
        const std::size_t exact {(f.size() - 1) * (shift + c.bit_length())};
        for (std::size_t precision {64}; precision < exact; precision *= 2) {
          const int sign {fixed_sign(f, c, shift, precision)};
          if (sign != 0) {
            return sign;
          }
        }
      }
      return value_at(f, c, e).sign();
    }

    /*!
     * \brief The number of sign changes of a sequence, its zeros skipped: Descartes's bound on the positive roots of
     *        the polynomial of those coefficients, exact when 0 or 1.
     * \param[in] a The sequence. \return The count.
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
      return count;
    }

    //! \brief `q(x + 2^k)` in place, by the classic `n²/2` additions. \param[in,out] a The coefficients of `q`.
    //! \param[in] k The shift's exponent.
    constexpr void taylor_shift(integer_coefficients& a,
                                std::size_t           k = 0)
    {
      // g(x + 2^k) = h(x / 2^k + 1) for h(y) = g(2^k y): scaled, shifted by 1 in place, scaled back exactly.
      const std::size_t size {a.size()};
      for (std::size_t j {1}; j < size; ++j) {
        a[j] <<= k * j;
      }
      for (std::size_t i {0}; i + 1 < size; ++i) {
        for (std::size_t j {size - 1}; j > i; --j) {
          a[j - 1] += a[j];
        }
      }
      for (std::size_t j {1}; j < size; ++j) {
        a[j] >>= k * j;
      }
    }

    //! \brief `x^n q(1 / x)`: the coefficients reversed. \param[in] a The coefficients of `q`. \return Them.
    [[nodiscard]] constexpr integer_coefficients reversed(const integer_coefficients& a)
    {
      integer_coefficients out(a.rbegin(), a.rend());
      return out;
    }

    //! \brief `⌈a / b⌉` for a positive `b`. \param[in] a,b The operands. \return It.
    [[nodiscard]] constexpr std::int64_t ceiling_quotient(std::int64_t a,
                                                          std::int64_t b) noexcept
    {
      return a >= 0 ? (a + b - 1) / b : -((-a) / b);
    }

    /*!
     * \brief An exponent `B` with every positive root of `q` below `2^B`, by Kioustelidis's bound
     *        `2 max (|a_i| / |a_n|)^(1/(n − i))` over the coefficients of the sign opposite to the leading one, each
     *        ratio bounded by a power of two from the bit lengths (`|a_i| < 2^L_i`, `|a_n| ≥ 2^(L_n − 1)`), so the
     *        bound is strict.
     * \param[in] q The coefficients, of degree at least 1, with a sign change.
     * \return The exponent.
     */
    [[nodiscard]] constexpr std::int64_t positive_root_bound(const integer_coefficients& q)
    {
      const std::size_t  n       {q.size() - 1};
      const int          leading {q[n].sign()};
      const auto         top     {static_cast<std::int64_t>(q[n].bit_length())};
      std::int64_t       largest {std::numeric_limits<std::int64_t>::min()};
      for (std::size_t i {0}; i < n; ++i) {
        if (q[i].sign() == -leading) {
          const auto excess {static_cast<std::int64_t>(q[i].bit_length()) - top + 1};
          largest = std::max(largest, ceiling_quotient(excess, static_cast<std::int64_t>(n - i)));
        }
      }
      return largest + 1;
    }

    /*!
     * \brief The Möbius map `x ↦ (a x + b) / (c x + d)` of a node of the continued fractions, its entries
     *        nonnegative and `d` positive, from `(0, ∞)` onto the node's interval: increasing when `ad − bc > 0`.
     */
    struct mobius
    {
      integer a; //!< The numerator's slope.
      integer b; //!< The numerator's constant.
      integer c; //!< The denominator's slope.
      integer d; //!< The denominator's constant.

      //! \brief Whether the map increases. \return Whether `ad − bc > 0`.
      [[nodiscard]] constexpr bool increasing() const
      {
        return b * c < a * d;
      }

      //! \brief The image of a positive rational. \param[in] x The point. \return `(a x + b) / (c x + d)`.
      [[nodiscard]] constexpr rational at(const rational& x) const
      {
        return rational {(a * x.numerator()) + (b * x.denominator()), (c * x.numerator()) + (d * x.denominator())};
      }
    };

    //! \brief `⌊log2 w⌋` for a positive rational. \param[in] w The rational. \return It.
    [[nodiscard]] constexpr std::int64_t floor_log2(const rational& w)
    {
      auto k {static_cast<std::int64_t>(w.numerator().bit_length()) -
              static_cast<std::int64_t>(w.denominator().bit_length())};
      if (w < dyadic(integer {1}, k)) {
        --k;
      }
      return k;
    }

    /*!
     * \brief A dyadic cell `[c·2^e, (c + 1)·2^e]` within `[low, high]` that holds the root of `f` in `(low, high)`, or
     *        that root itself when dyadic. On the grid of `2^e ≤ (high − low) / 2`, the signs at the points inside
     *        find the cell between two grid points of `[low, high]` around the root, or else an interval half as wide
     *        with a grid point for an end (which stays one on the finer grids). An end of the continued fractions may
     *        lie far closer to the root than the interval's width (between two close roots): when one end has moved
     *        twice in a row, the root is sought near the other with a single point at `2^(e − 2), 2^(e − 4), …` from
     *        it, galloping, so a root at `δ` from an end costs `O(log log(1/δ))` points instead of `log(1/δ)`.
     * \param[in] f The factor, square-free. \param[in] low,high The ends, nonnegative: `[low, high]` holds no other
     *        root but at its ends. \param[in] left The factor's sign between `low` and the root.
     * \param[in] factor The factor's index.
     * \return The root.
     */
    [[nodiscard]] constexpr isolated_root dyadic_cell(const integer_coefficients& f,
                                                      rational                    low,
                                                      rational                    high,
                                                      int                         left,
                                                      std::size_t                 factor)
    {
      constexpr std::size_t widest    {30}; // the largest doubling of the gallop's gap, 2^30 bits
      std::size_t           near_low  {0};  // how many times in a row `high` has moved: the root near `low`
      std::size_t           near_high {0};
      // The exponent of the last gallop's point that overshot (the root lay farther from the end): the next gallops
      // go halfway there, a bisection of the exponent. A guess that only saves points: any point inside will do.
      std::int64_t deepest {std::numeric_limits<std::int64_t>::max()}; // none yet
      while (true) {
        std::int64_t      e      {floor_log2(high - low) - 1};
        const std::size_t streak {std::max(near_low, near_high)};
        const bool        gallop {streak >= 2};
        if (gallop) {
          const auto gap {static_cast<std::int64_t>(std::uint64_t {1} << std::min(streak - 1, widest))};
          e = deepest < e ? e - ((e - deepest + 1) / 2) : e - gap;
        }
        const rational unit {dyadic(integer {1}, -e)};
        // The grid points inside, tested in turn (one, at the end the root is near, when galloping); the root lies
        // above each of the left sign.
        integer from {floor(low * unit) + integer {1}};
        integer to   {ceil(high * unit) - integer {1}};
        if (near_low >= 2) {
          to = from;
        }
        else if (near_high >= 2) {
          from = to;
        }
        integer j      {from};
        bool    behind {dyadic(from - integer {1}, e) == low}; // a grid point at or below the root, j − 1
        bool    broke  {false};
        for (; j <= to; ++j) {
          const int sign {sign_at(f, j, e)};
          if (sign == 0) {
            return {.c = j, .e = e, .exact = true, .left_sign = 0, .factor = factor, .grid = 2};
          }
          if (sign != left) {
            broke = true;
            break;
          }
          behind = true;
        }
        // The root lies below j when the sign broke there, or when j is `high` itself.
        if (behind && (broke || dyadic(j, e) == high)) {
          return {.c = j - integer {1}, .e = e, .exact = false, .left_sign = 0, .factor = factor, .grid = 2};
        }
        if (gallop && broke == (near_high >= 2)) {
          deepest = e; // the point lay on the near side of the root
        }
        if (broke) {
          high = dyadic(j, e);
          ++near_low;
          near_high = 0;
        }
        else {
          low = dyadic(j - integer {1}, e);
          ++near_high;
          near_low = 0;
        }
      }
    }

    /*!
     * \brief The positive roots of a square-free polynomial without a root at 0, by continued fractions (the method of
     *        Vincent, Akritas and Strzeboński): each node is `g = (cx + d)^n f(M(x))`, whose positive roots are those of
     *        `f` in the map `M`'s interval; Descartes's rule counts them, a node of one gives its interval, and a node
     *        of more moves past a lower bound of its roots when it is at least 1, then splits at 1 into `g(x + 1)` and
     *        `(x + 1)^n g(1 / (x + 1))`. A root at a split is rational: dyadic, it is exact; otherwise it is isolated
     *        between lower bounds of the two sides' roots. The bisection this replaces doubled the coefficients' size
     *        at each level; here they grow with the partial quotients only.
     * \param[in] f The coefficients. \param[in] scale The exponent `K` of a bound `2^K` of the roots.
     * \param[in] factor The factor's index. \param[out] out Receives the roots, in the cells of \ref dyadic_cell.
     * \param[in] stop Polled at each node.
     */
    constexpr void isolate_positive(const integer_coefficients& f,
                                    std::int64_t                scale,
                                    std::size_t                 factor,
                                    std::vector<isolated_root>& out,
                                    stop_flag                   stop)
    {
      struct node
      {
        integer_coefficients g;
        mobius               m;
      };

      const rational    one {integer {1}};
      std::vector<node> pending;
      pending.push_back({.g = f, .m = {.a = integer {1}, .b = integer {}, .c = integer {}, .d = integer {1}}});
      while (!pending.empty()) {
        algebraical::detail::throw_if_stopped(stop);
        node current            {std::move(pending.back())};
        pending.pop_back();
        integer_coefficients& g {current.g};
        mobius&               m {current.m};
        const std::size_t     v {sign_variations(g)};
        if (v == 1) {
          // The root lies between M(0) and M(∞), ∞ being the bound when c = 0; f's sign next to the lower end is g's
          // near 0 when M increases, near ∞ otherwise.
          // (No conditional operator between rationals: MSVC's constant evaluator gets it wrong.)
          const rational at_zero     {m.b, m.d};
          rational       at_infinity {dyadic(integer {1}, scale)};
          if (!m.c.is_zero()) {
            at_infinity = rational {m.a, m.c};
          }
          if (m.increasing()) {
            out.push_back(dyadic_cell(f, at_zero, at_infinity, g.front().sign(), factor));
          }
          else {
            out.push_back(dyadic_cell(f, at_infinity, at_zero, g.back().sign(), factor));
          }
          continue;
        }
        if (v == 0) {
          continue;
        }
        // Every positive root above 2^k ≥ 1: move past it (no root there, the bound being strict) and count again.
        const std::int64_t bound {positive_root_bound(reversed(g))};
        if (bound <= 0) {
          const auto k {static_cast<std::size_t>(-bound)};
          taylor_shift(g, k);
          m.b += m.a << k;
          m.d += m.c << k;
          pending.push_back(std::move(current));
          continue;
        }
        integer_coefficients right {g};
        taylor_shift(right);
        const bool at_one          {right.front().is_zero()};
        if (at_one) {
          right.erase(right.begin());
        }
        const std::size_t    beyond {sign_variations(right)};
        integer_coefficients left;
        // Descartes's counts add up to at most the parent's: when the right side and the root at 1 take them all, the
        // left side has none.
        if (beyond + static_cast<std::size_t>(at_one) < v) {
          left = reversed(g);
          taylor_shift(left);
          if (at_one) {
            left.erase(left.begin());
          }
        }
        if (at_one) {
          const rational root {m.a + m.b, m.c + m.d};
          const integer& q    {root.denominator()};
          if (q == (integer {1} << (q.bit_length() - 1))) {
            out.push_back({.c         = root.numerator(), .e = 1 - static_cast<std::int64_t>(q.bit_length()), .exact = true,
                           .left_sign = 0, .factor = factor, .grid = 2});
          }
          else {
            // Between 1/(1 + ℓ) and 1 + r, ℓ and r lower bounds of the two sides' roots (1 for a side without), g has
            // no other root; f's sign left of the root is −g's right of 1 when M increases.
            const auto gap = [&](const integer_coefficients& side) {
                               rational lowest {one};
                               if (sign_variations(side) != 0) {
                                 lowest = dyadic(integer {1}, -positive_root_bound(reversed(side)));
                               }
                               return lowest;
                             };
            const rational ell       {gap(left)};
            const rational r         {gap(right)};
            const rational left_end  {m.at(one / (one + ell))};
            const rational right_end {m.at(one + r)};
            const int      sign      {right.front().sign()};
            if (m.increasing()) {
              out.push_back(dyadic_cell(f, left_end, right_end, -sign, factor));
            }
            else {
              out.push_back(dyadic_cell(f, right_end, left_end, sign, factor));
            }
          }
        }
        if (!left.empty()) {
          pending.push_back({.g = std::move(left), .m = {.a = m.b, .b = m.a + m.b, .c = m.d, .d = m.c + m.d}});
        }
        pending.push_back({.g = std::move(right), .m = {.a = m.a, .b = m.a + m.b, .c = m.c, .d = m.c + m.d}});
      }
    }

    /*!
     * \brief The roots of a square-free factor: 0 when it divides, then the positive ones and the negative ones (the
     *        positive roots of `f(−x)`, mirrored), within Cauchy's bound `1 + max |a_i| / |a_n| ≤ 2^K`.
     * \param[in] f The factor's coefficients, square-free, of degree at least 1. \param[in] factor Its index.
     * \param[out] out Receives the roots. \param[in] stop Polled at each node of the isolation.
     */
    constexpr void isolate_square_free(integer_coefficients        f,
                                       std::size_t                 factor,
                                       std::vector<isolated_root>& out,
                                       stop_flag                   stop = nullptr)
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
      const auto excess {static_cast<std::int64_t>(largest) - static_cast<std::int64_t>(f[n].bit_length()) + 1};
      const auto scale  {std::max(excess, std::int64_t {0}) + 1};
      isolate_positive(f, scale, factor, out, stop);
      for (std::size_t i {1}; i <= n; i += 2) {
        f[i] = -f[i];
      }
      const std::size_t from {out.size()};
      isolate_positive(f, scale, factor, out, stop);
      for (std::size_t i {from}; i < out.size(); ++i) {
        isolated_root& r {out[i]};
        r.c = -r.c; // [c, c + 1] mirrored is [−c − 1, −c]
        if (!r.exact) {
          r.c -= integer {1};
        }
      }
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
     * \param[in] parts The parts' coefficients. \param[in] stop Polled at each node and each round of bisections.
     * \return The roots.
     */
    [[nodiscard]] constexpr std::vector<isolated_root> isolate_all(const std::vector<integer_coefficients>& parts,
                                                                   stop_flag                                stop)
    {
      std::vector<isolated_root> roots;
      for (std::size_t i {0}; i < parts.size(); ++i) {
        isolate_square_free(parts[i], i, roots, stop);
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
        algebraical::detail::throw_if_stopped(stop);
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
    //! \param[in] stop Polled as \ref isolate_all does. \return The intervals, increasing.
    [[nodiscard]] constexpr std::vector<real_root_interval> root_intervals(const polynomial<integer>& p,
                                                                           stop_flag                  stop)
    {
      const square_free_parts          decomposition {square_free_coefficients(p)};
      std::vector<real_root_interval>  out;
      for (const isolated_root& r : isolate_all(decomposition.parts, stop)) {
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
     * \param[in] stop Polled at each refinement. \return The ball.
     */
    [[nodiscard]] constexpr real::ball enclose(const integer_coefficients& f,
                                               isolated_root&              r,
                                               std::size_t                 precision,
                                               stop_flag                   stop = nullptr)
    {
      while (!r.exact) {
        algebraical::detail::throw_if_stopped(stop);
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
     * \param[in] p The polynomial, nonzero. \param[in] precision `p`. \param[in] stop Polled at each node of the
     *            isolation and each refinement. \return The roots, increasing.
     */
    [[nodiscard]] constexpr std::vector<real_root> root_balls(const polynomial<integer>& p,
                                                              std::size_t                precision,
                                                              stop_flag                  stop = nullptr)
    {
      static_cast<void>(real::detail::checked_precision(precision)); // even without a root to enclose
      const square_free_parts    decomposition {square_free_coefficients(p)};
      std::vector<isolated_root> roots         {isolate_all(decomposition.parts, stop)};
      std::vector<std::size_t>   bits(roots.size(), precision);
      std::vector<real_root>     out;
      out.reserve(roots.size());
      for (isolated_root& r : roots) {
        out.push_back({.value        = enclose(decomposition.parts[r.factor], r, precision, stop),
                       .multiplicity = decomposition.multiplicities[r.factor]});
      }
      bool parted {false};
      while (!parted) {
        parted = true;
        for (std::size_t i {0}; i + 1 < out.size(); ++i) {
          if (!below(out[i].value, out[i + 1].value)) {
            for (const std::size_t k : {i, i + 1}) {
              bits[k]      = std::min(2 * bits[k], real::max_precision);
              out[k].value = enclose(decomposition.parts[roots[k].factor], roots[k], bits[k], stop);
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
   * \param[in] stop A flag that stops the computation, polled at each node of the isolation and each refinement;
   *            none by default.
   * \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<real_root_interval> real_root_intervals(const polynomial<integer>& p,
                                                                              stop_flag                  stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_intervals(p, stop);
  }

  /*!
   * \brief The real roots of a rational polynomial, isolated (those of its primitive part over the integers).
   * \param[in] p The polynomial, nonzero.
   * \return The intervals, one per distinct real root, increasing.
   * \param[in] stop A flag that stops the computation, polled at each node of the isolation and each refinement;
   *            none by default.
   * \throws std::domain_error when the polynomial is zero. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<real_root_interval> real_root_intervals(const polynomial<rational>& p,
                                                                              stop_flag                   stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_intervals(detail::integer_part(p), stop);
  }

  /*!
   * \brief The real roots of an integer polynomial, each in a ball of `precision` bits whose radius is within a few
   *        units of the midpoint's last place (exact for a root found exactly and representable), with its
   *        multiplicity. Roots closer together than `precision` bits resolve get balls of more bits, as many as
   *        part them.
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' least precision, in bits.
   * \return The roots, increasing; the balls pairwise disjoint, each holding one root.
   * \param[in] stop A flag that stops the computation, polled at each node of the isolation and each refinement;
   *            none by default.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<real_root> real_roots(const polynomial<integer>& p,
                                                            std::size_t                precision,
                                                            stop_flag                  stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_balls(p, precision, stop);
  }

  /*!
   * \brief The real roots of a rational polynomial, each in a ball of `precision` bits or more, with its
   *        multiplicity (those of its primitive part over the integers).
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' least precision, in bits.
   * \return The roots, increasing; the balls pairwise disjoint, each holding one root.
   * \param[in] stop A flag that stops the computation, polled at each node of the isolation and each refinement;
   *            none by default.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<real_root> real_roots(const polynomial<rational>& p,
                                                            std::size_t                 precision,
                                                            stop_flag                   stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::root_balls(detail::integer_part(p), precision, stop);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_REAL_ROOTS_HPP
