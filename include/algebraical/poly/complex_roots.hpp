/*!
 * \file algebraical/poly/complex_roots.hpp
 * \brief The complex roots of a polynomial over the integers or the rationals, each in a
 *        \ref algebraical::real::complex_ball "complex ball" of a chosen precision, with its multiplicity: the real
 *        roots from their exact isolation (\ref real_roots.hpp), the others found by Aberth's iteration and proven by
 *        the inclusion disks of Weierstrass's corrections.
 *
 * For a square-free `f` of degree `n` and distinct points `z_1 … z_n`, the disks of centre `z_i` and radius
 * `n |W_i|`, `W_i = f(z_i) / (a_n ∏_{j ≠ i} (z_i − z_j))`, hold every root, and a union of `k` of them apart from the
 * others holds exactly `k` (Braess and Hadeler). The radii are computed in balls, so the disks are proven. A disk that
 * misses the real axis and every other disk holds one root, not real; when as many such disks are found as `f` has
 * non-real roots (`n` less its real roots, counted exactly), those are all of them, and the disks on the axis (which
 * may meet, around a cluster of real roots) hold the real ones. Otherwise, or when a disk is wider than the precision
 * asks, the working precision doubles and the iteration resumes.
 */
#ifndef ALGEBRAICAL_POLY_COMPLEX_ROOTS_HPP
#define ALGEBRAICAL_POLY_COMPLEX_ROOTS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "../real/ball.hpp"
#include "../real/complex.hpp"
#include "../real/functions.hpp"
#include "polynomial.hpp"
#include "real_roots.hpp"

namespace algebraical {

  //! \brief A complex root enclosed in a complex ball, and its multiplicity.
  struct complex_root
  {
    real::complex_ball value;        //!< A complex ball that holds the root.
    std::uint64_t      multiplicity; //!< The root's multiplicity, positive.
  };

  namespace detail {

    //! \brief A complex number of two `bigfloat`s, the iteration's approximations.
    struct complex_point
    {
      real::bigfloat re; //!< The real part.
      real::bigfloat im; //!< The imaginary part.
    };

    //! \brief The larger part of a point in magnitude. \param[in] z The point. \return `max(|re|, |im|)`.
    [[nodiscard]] constexpr real::bigfloat larger_part(const complex_point& z)
    {
      real::bigfloat re {real::detail::magnitude(z.re)};
      real::bigfloat im {real::detail::magnitude(z.im)};
      if (re < im) {
        return im;
      }
      return re;
    }

    //! \brief `x + y` to nearest. \param[in] x,y The terms. \param[in] w The precision. \return It.
    [[nodiscard]] constexpr complex_point point_add(const complex_point& x,
                                                    const complex_point& y,
                                                    std::size_t          w)
    {
      return {.re = add(x.re, y.re, w), .im = add(x.im, y.im, w)};
    }

    //! \brief `x − y` to nearest. \param[in] x,y The terms. \param[in] w The precision. \return It.
    [[nodiscard]] constexpr complex_point point_sub(const complex_point& x,
                                                    const complex_point& y,
                                                    std::size_t          w)
    {
      return {.re = sub(x.re, y.re, w), .im = sub(x.im, y.im, w)};
    }

    //! \brief `x · y` to nearest. \param[in] x,y The factors. \param[in] w The precision. \return It.
    [[nodiscard]] constexpr complex_point point_mul(const complex_point& x,
                                                    const complex_point& y,
                                                    std::size_t          w)
    {
      return {.re = sub(mul(x.re, y.re, w), mul(x.im, y.im, w), w),
              .im = add(mul(x.re, y.im, w), mul(x.im, y.re, w), w)};
    }

    //! \brief `x / y` to nearest. \param[in] x,y The dividend and the divisor, nonzero. \param[in] w The precision.
    //! \return It.
    [[nodiscard]] constexpr complex_point point_div(const complex_point& x,
                                                    const complex_point& y,
                                                    std::size_t          w)
    {
      const real::bigfloat norm {add(mul(y.re, y.re, w), mul(y.im, y.im, w), w)};
      return {.re = div(add(mul(x.re, y.re, w), mul(x.im, y.im, w), w), norm, w),
              .im = div(sub(mul(x.im, y.re, w), mul(x.re, y.im, w), w), norm, w)};
    }

    /*!
     * \brief The starting points of the iteration: `n` points on the circle of radius `2^k`, `k` the rounded
     *        `log2 |a_0 / a_n| / n` (the roots' geometric mean), at angles `2πj / n + 1/4`, the offset keeping them
     *        off the real axis and from conjugate pairs.
     * \param[in] f The coefficients, of degree at least 1, `a_0` nonzero. \param[in] w The precision.
     * \param[in] stop Polled at each point. \return The points.
     */
    [[nodiscard]] constexpr std::vector<complex_point> starting_points(const integer_coefficients& f,
                                                                       std::size_t                 w,
                                                                       stop_flag                   stop)
    {
      const std::size_t  n                  {f.size() - 1};
      const auto         degree             {static_cast<std::int64_t>(n)};
      const std::int64_t spread             {static_cast<std::int64_t>(f.front().bit_length()) -
                                             static_cast<std::int64_t>(f.back().bit_length())};
      const std::int64_t             k      {(spread >= 0 ? spread + (degree / 2) : spread - (degree / 2)) / degree};
      const real::bigfloat           step   {div(mul(real::pi(w, real::rounding_mode::nearest_even, stop), real::bigfloat {integer {2}}, w),
                                                 real::bigfloat {integer {degree}}, w)};
      const real::bigfloat           offset {real::bigfloat::from_parts(integer {1}, -2)};
      std::vector<complex_point>     out;
      for (std::size_t j {0}; j < n; ++j) {
        algebraical::detail::throw_if_stopped(stop);
        const real::bigfloat angle {add(mul(step, real::bigfloat {integer {static_cast<std::uint64_t>(j)}}, w), offset, w)};
        out.push_back({.re = real::detail::times_power_of_two(real::cos(angle, w), k),
                       .im = real::detail::times_power_of_two(real::sin(angle, w), k)});
      }
      return out;
    }

    /*!
     * \brief One sweep of Aberth's iteration, each point moved in turn by `N / (1 − N S)`, `N = f(z) / f'(z)` and
     *        `S = Σ 1 / (z − z_j)` over the other points as they stand.
     * \param[in] f The coefficients, at the precision. \param[in,out] z The points. \param[in] w The precision.
     * \param[in] stop Polled at each point. \return Whether every move was below `2^(4 − w)` of its point's magnitude.
     */
    [[nodiscard]] constexpr bool aberth_sweep(const std::vector<real::bigfloat>& f,
                                              std::vector<complex_point>&        z,
                                              std::size_t                        w,
                                              stop_flag                          stop)
    {
      const complex_point one     {.re = real::bigfloat {integer {1}}, .im = real::bigfloat {}};
      bool                settled {true};
      for (std::size_t i {0}; i < z.size(); ++i) {
        algebraical::detail::throw_if_stopped(stop);
        // f(z) and f'(z) by Horner's rule.
        complex_point value {.re = f.back(), .im = real::bigfloat {}};
        complex_point slope {};
        for (std::size_t k {f.size() - 1}; k > 0; --k) {
          slope = point_add(point_mul(slope, z[i], w), value, w);
          value = point_add(point_mul(value, z[i], w), complex_point {.re = f[k - 1], .im = real::bigfloat {}}, w);
        }
        complex_point sum {};
        for (std::size_t j {0}; j < z.size(); ++j) {
          if (j != i) {
            sum = point_add(sum, point_div(one, point_sub(z[i], z[j], w), w), w);
          }
        }
        const complex_point ratio  {point_div(value, slope, w)};
        complex_point       move   {point_div(ratio, point_sub(one, point_mul(ratio, sum, w), w), w)};
        // 1 - N S (or f') may vanish exactly, on the regular circle of the start above all: the point then takes
        // a step of its own size, off its ray, and the iteration goes on from there. (A division by zero leaves
        // both parts infinite or NaN, and a finite overflow throws, so the real part tells.)
        if (!move.re.is_finite()) {
          const real::bigfloat step {real::detail::times_power_of_two(larger_part(z[i]), -2)};
          move = {.re = step, .im = -step};
        }
        z[i] = point_sub(z[i], move, w);
        const real::bigfloat size  {larger_part(move)};
        const real::bigfloat scale {larger_part(z[i])};
        if (!size.is_zero() && real::detail::leading(size) > real::detail::leading(scale) + 4 - real::detail::signed_bits(w)) {
          settled = false;
        }
      }
      return settled;
    }

    /*!
     * \brief The radii of the inclusion disks, `n |f(z_i) / (a_n ∏_{j ≠ i} (z_i − z_j))|`, each an upper bound
     *        computed in complex balls (NaN when a ball holds 0, which no comparison passes).
     * \param[in] f The coefficients. \param[in] z The points. \param[in] w The precision.
     * \param[in] stop Polled at each point. \return The radii.
     */
    [[nodiscard]] constexpr std::vector<real::bigfloat> inclusion_radii(const integer_coefficients&       f,
                                                                        const std::vector<complex_point>& z,
                                                                        std::size_t                       w,
                                                                        stop_flag                         stop)
    {
      std::vector<real::complex_ball> coefficients;
      coefficients.reserve(f.size());
      for (const integer& a : f) {
        coefficients.emplace_back(real::ball {a, w});
      }
      std::vector<real::complex_ball> points;
      points.reserve(z.size());
      for (const complex_point& p : z) {
        points.emplace_back(real::ball {p.re}, real::ball {p.im});
      }
      const real::bigfloat        degree {integer {static_cast<std::uint64_t>(z.size())}};
      std::vector<real::bigfloat> out;
      out.reserve(z.size());
      for (std::size_t i {0}; i < points.size(); ++i) {
        algebraical::detail::throw_if_stopped(stop);
        real::complex_ball value {coefficients.back()};
        for (std::size_t k {coefficients.size() - 1}; k > 0; --k) {
          value = add(mul(value, points[i], w), coefficients[k - 1], w);
        }
        real::complex_ball product {coefficients.back()};
        for (std::size_t j {0}; j < points.size(); ++j) {
          if (j != i) {
            product = mul(product, sub(points[i], points[j], w), w);
          }
        }
        out.push_back(real::detail::up_mul(degree, real::detail::largest_modulus(div(value, product, w))));
      }
      return out;
    }

    /*!
     * \brief Whether two disks are apart: `|a − b| > r + s`, the distance's square bounded below.
     * \param[in] a,b The centres. \param[in] r,s The radii. \return Whether, proven.
     */
    [[nodiscard]] constexpr bool apart(const complex_point&  a,
                                       const complex_point&  b,
                                       const real::bigfloat& r,
                                       const real::bigfloat& s)
    {
      using real::rounding_mode;
      constexpr std::size_t bits {64};
      const real::bigfloat  dx   {sub(a.re, b.re, bits, rounding_mode::toward_zero)};
      const real::bigfloat  dy   {sub(a.im, b.im, bits, rounding_mode::toward_zero)};
      const real::bigfloat  near {add(mul(dx, dx, bits, rounding_mode::toward_negative),
                                      mul(dy, dy, bits, rounding_mode::toward_negative), bits,
                                      rounding_mode::toward_negative)};
      const real::bigfloat  sum  {real::detail::up_add(r, s)};
      return real::detail::up_mul(sum, sum) < near;
    }

    /*!
     * \brief The non-real roots of a square-free factor, each in a complex ball of `p` bits: Aberth's iteration at a
     *        working precision that doubles until the inclusion disks are apart, as many miss the real axis as the
     *        factor has non-real roots, and each of those is within `2^(−p − 1)` of its centre's larger part.
     * \param[in] f The factor, square-free, of degree at least 2, 0 not among its roots. \param[in] count Its
     *            non-real roots, at least 2.
     * \param[in] precision `p`. \param[in] stop Polled at each point of the starting points, of each sweep and of
     *            the radii. \return The roots.
     */
    [[nodiscard]] constexpr std::vector<real::complex_ball> non_real_roots(const integer_coefficients& f,
                                                                           std::size_t                 count,
                                                                           std::size_t                 precision,
                                                                           stop_flag                   stop)
    {
      const std::size_t                              n {f.size() - 1};
      std::size_t                                    w {std::max<std::size_t>(precision + 32, 64)};
      std::vector<complex_point>                     z {starting_points(f, w, stop)};
      std::optional<std::vector<real::complex_ball>> found;
      while (!found.has_value()) {
        std::vector<real::bigfloat> c;
        c.reserve(f.size());
        for (const integer& a : f) {
          c.emplace_back(a, w);
        }
        bool settled {false};
        for (std::size_t sweep {0}; sweep < (4 * n) + 40 && !settled; ++sweep) {
          settled = aberth_sweep(c, z, w, stop);
        }
        const std::vector<real::bigfloat> radii {inclusion_radii(f, z, w, stop)};
        // A disk off the real axis and apart from every other is a component of its own: one root, not real. The
        // disks that meet the axis may meet one another (a cluster of real roots): when the disks off it are as many
        // as the non-real roots, the rest are the real ones, which the exact isolation gives.
        std::vector<bool> off(n);
        for (std::size_t i {0}; i < n; ++i) {
          off[i] = radii[i] < real::detail::magnitude(z[i].im);
        }
        bool proven {true};
        for (std::size_t i {0}; i < n && proven; ++i) {
          for (std::size_t j {i + 1}; j < n && proven; ++j) {
            proven = (!off[i] && !off[j]) || apart(z[i], z[j], radii[i], radii[j]);
          }
        }
        std::vector<real::complex_ball> out;
        for (std::size_t i {0}; i < n && proven; ++i) {
          if (off[i]) {
            proven = !(larger_part(z[i]) < real::detail::times_power_of_two(radii[i], real::detail::signed_bits(precision) + 1));
            const real::bigfloat re {round(z[i].re, precision)};
            const real::bigfloat im {round(z[i].im, precision)};
            out.emplace_back(real::ball {re, real::detail::up_add(radii[i], real::detail::rounding_error(re, precision))},
                             real::ball {im, real::detail::up_add(radii[i], real::detail::rounding_error(im, precision))});
          }
        }
        if (proven && out.size() == count) {
          found = std::move(out);
        }
        else {
          w = real::detail::checked_precision(2 * w);
          // Two points on the real axis leave it only by their rounding errors, too slowly for a close conjugate
          // pair: a point whose disk meets the axis starts again half a radius off it.
          if (!settled) {
            for (std::size_t i {0}; i < n; ++i) {
              if (!off[i] && radii[i] < larger_part(z[i])) { // an infinite radius compares false
                const real::bigfloat half {real::detail::times_power_of_two(radii[i], -1)};
                z[i].im = add(z[i].im, half, w);
              }
            }
          }
        }
      }
      return std::move(*found);
    }

    /*!
     * \brief The complex roots of an integer polynomial, each in a complex ball of `p` bits, with its multiplicity:
     *        the real ones from \ref root_balls, the others from \ref non_real_roots on each square-free part.
     * \param[in] p The polynomial, nonzero. \param[in] precision `p`. \param[in] stop Polled at each node of the
     *            real isolation, each refinement and each point of Aberth's sweeps.
     * \return The roots, by the midpoints of their real parts, then of their imaginary parts; two balls that met
     *         were computed again with twice the bits, across the parts and the real roots, until none meet.
     */
    [[nodiscard]] constexpr std::vector<complex_root> complex_root_balls(const polynomial<integer>& p,
                                                                         std::size_t                precision,
                                                                         stop_flag                  stop)
    {
      const square_free_parts                decomposition {square_free_coefficients(p)};
      const std::size_t                      parts         {decomposition.parts.size()};
      std::vector<std::size_t>               count(parts, 0);
      for (std::size_t k {0}; k < parts; ++k) {
        std::vector<isolated_root> on_axis {};
        isolate_square_free(decomposition.parts[k], 0, on_axis, stop);
        count[k] = decomposition.parts[k].size() - 1 - on_axis.size();
      }
      // One group of balls per part, the real roots' last; two balls that meet take twice the bits.
      std::vector<std::vector<complex_root>> groups(parts + 1);
      std::vector<std::size_t>               bits(parts + 1, precision);
      std::vector<bool>                      stale(parts + 1, true);
      bool                                   parted {false};
      while (!parted) {
        for (std::size_t k {0}; k <= parts; ++k) {
          if (!stale[k]) {
            continue;
          }
          groups[k].clear();
          if (k == parts) {
            for (real_root& r : root_balls(p, bits[k], stop)) {
              groups[k].push_back({.value = real::complex_ball {std::move(r.value)}, .multiplicity = r.multiplicity});
            }
          }
          else if (count[k] > 0) {
            // The root 0 is real, and Aberth's iteration never settles on it (each move exceeds the point it leaves).
            integer_coefficients f {decomposition.parts[k]};
            if (f.front().is_zero()) {
              f.erase(f.begin());
            }
            for (real::complex_ball& z : non_real_roots(f, count[k], bits[k], stop)) {
              groups[k].push_back({.value = std::move(z), .multiplicity = decomposition.multiplicities[k]});
            }
          }
          stale[k] = false;
        }
        for (std::size_t k {0}; k <= parts; ++k) {
          for (std::size_t l {k}; l <= parts; ++l) {
            for (std::size_t i {0}; i < groups[k].size(); ++i) {
              for (std::size_t j {k == l ? i + 1 : 0}; j < groups[l].size(); ++j) {
                if (overlaps(groups[k][i].value, groups[l][j].value)) {
                  stale[k] = true;
                  stale[l] = true;
                }
              }
            }
          }
        }
        parted = true;
        for (std::size_t k {0}; k <= parts; ++k) {
          if (stale[k]) {
            bits[k] = real::detail::checked_precision(2 * bits[k]);
            parted  = false;
          }
        }
      }
      std::vector<complex_root> out;
      for (std::vector<complex_root>& group : groups) {
        for (complex_root& r : group) {
          out.push_back(std::move(r));
        }
      }
      std::ranges::sort(out, [](const complex_root& a, const complex_root& b) {
                          const real::bigfloat& x {a.value.real().midpoint()};
                          const real::bigfloat& y {b.value.real().midpoint()};
                          return x < y || (x == y && a.value.imaginary().midpoint() < b.value.imaginary().midpoint());
                        });
      return out;
    }
  } // namespace detail

  /*!
   * \brief The complex roots of an integer polynomial, each in a complex ball of `precision` bits, with its
   *        multiplicity: a real root's ball has an imaginary part of exactly 0 (and the bits \ref real_roots gives
   *        it), a non-real root's is proven by an inclusion disk within `2^(−precision − 1)` of its larger part. Roots
   *        closer together than `precision` bits resolve get balls of more bits, so that the balls are disjoint.
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' precision, in bits.
   * \return The distinct roots, by the midpoints of their real parts, then of their imaginary parts (roots of
   *         equal real part, a conjugate pair among them, in no particular order); the balls pairwise disjoint.
   * \param[in] stop A flag that stops the computation, polled at each node of the real isolation, each refinement
   *            and each point of Aberth's sweeps; none by default.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<complex_root> complex_roots(const polynomial<integer>& p,
                                                                  std::size_t                precision,
                                                                  stop_flag                  stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::complex_root_balls(p, precision, stop);
  }

  /*!
   * \brief The complex roots of a rational polynomial (those of its primitive part over the integers), each in a
   *        complex ball of `precision` bits, with its multiplicity.
   * \param[in] p The polynomial, nonzero. \param[in] precision The balls' precision, in bits.
   * \return The distinct roots, by the midpoints of their real parts, then of their imaginary parts (roots of
   *         equal real part, a conjugate pair among them, in no particular order).
   * \param[in] stop A flag that stops the computation, polled at each node of the real isolation, each refinement
   *            and each point of Aberth's sweeps; none by default.
   * \throws std::domain_error when the polynomial is zero. \throws std::invalid_argument for a precision of 0 or past
   *         `real::max_precision`. \throws algebraical::stopped when `stop` is set.
   */
  [[nodiscard]] constexpr std::vector<complex_root> complex_roots(const polynomial<rational>& p,
                                                                  std::size_t                 precision,
                                                                  stop_flag                   stop = nullptr)
  {
    detail::require_nonzero(p.is_zero());
    return detail::complex_root_balls(detail::integer_part(p), precision, stop);
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_COMPLEX_ROOTS_HPP
