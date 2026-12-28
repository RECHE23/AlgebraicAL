/*!
 * \file algebraical/poly/functions.hpp
 * \brief The functions of a \ref algebraical::polynomial "polynomial": division with remainder over a field and
 *        pseudo-division over any ring, the derivative and composition, content and primitive part, greatest common
 *        divisors (Euclid's over a field, over the integers the subresultant sequence or Brown's multimodular method),
 *        Bézout's coefficients,
 *        resultants and discriminants.
 *
 *        Over the integers, the subresultant sequence keeps the coefficients' growth linear by dividing each
 *        pseudo-remainder by a factor it is known to hold (Collins, Brown), and from degree 8 the GCD is the
 *        multimodular one (\ref algebraical/poly/modular.hpp); over the rationals, a GCD is taken over
 *        the integers on the primitive parts. Over residues, a division by a leading coefficient that is not a unit
 *        throws `std::domain_error`, so a composite modulus serves until it meets a zero divisor.
 */
#ifndef ALGEBRAICAL_POLY_FUNCTIONS_HPP
#define ALGEBRAICAL_POLY_FUNCTIONS_HPP

#include <algorithm>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include "../core/error.hpp"
#include "../core/stop.hpp"
#include "../field/ring.hpp"
#include "../integer/functions.hpp"
#include "../integer/value.hpp"
#include "../rational/value.hpp"
#include "modular.hpp"
#include "polynomial.hpp"

namespace algebraical {

  //! \brief A quotient and a remainder of polynomials. \tparam R The coefficient ring.
  template <ring R>
  struct polynomial_division
  {
    polynomial<R> quotient;  //!< The quotient.
    polynomial<R> remainder; //!< The remainder, of degree below the divisor's.
  };

  //! \brief A GCD and Bézout's coefficients, `s · a + t · b = g`. \tparam R The coefficient field.
  template <field R>
  struct polynomial_bezout
  {
    polynomial<R> gcd; //!< `g`, monic (zero when both operands are).
    polynomial<R> s;   //!< `s`, of degree below `deg b − deg g` (see \ref gcdext for the exceptions).
    polynomial<R> t;   //!< `t`, of degree below `deg a − deg g` (see \ref gcdext for the exceptions).
  };

  namespace detail {

    //! \brief The zero polynomial over a polynomial's ring. \param[in] p The polynomial. \return Zero.
    template <ring R>
    [[nodiscard]] constexpr polynomial<R> zero_like(const polynomial<R>& p)
    {
      return polynomial<R> {std::vector<R> {}, p.context()};
    }

    //! \brief The constant 1 over a polynomial's ring. \param[in] p The polynomial. \return One.
    template <ring R>
    [[nodiscard]] constexpr polynomial<R> one_like(const polynomial<R>& p)
    {
      return polynomial<R> {std::vector<R> {p.one()}, p.context()};
    }

    //! \brief `x^e` by squaring. \param[in] x The base. \param[in] e The exponent. \param[in] one The ring's one.
    //! \return The power.
    template <ring R>
    [[nodiscard]] constexpr R power(R             x,
                                    std::uint64_t e,
                                    R             one)
    {
      while (e != 0) {
        if ((e & 1U) != 0) {
          one = one * x;
        }
        x   = x * x;
        e >>= 1U;
      }
      return one;
    }

    //! \brief A polynomial divided by an integer that divides each of its coefficients. \param[in] p The polynomial.
    //! \param[in] d The divisor, nonzero. \return `p / d`.
    [[nodiscard]] constexpr polynomial<integer> divide_exact(const polynomial<integer>& p,
                                                             const integer&             d)
    {
      std::vector<integer> out;
      out.reserve(p.coefficients().size());
      for (const integer& c : p.coefficients()) {
        out.push_back(c / d);
      }
      return polynomial<integer> {std::move(out)};
    }

    //! \brief A polynomial over the integers with a positive leading coefficient: it or its opposite.
    //! \param[in] p The polynomial. \return It, its sign changed when its leading coefficient is negative.
    [[nodiscard]] constexpr polynomial<integer> positive_leading(polynomial<integer> p)
    {
      if (p.leading().is_negative()) {
        p = -p;
      }
      return p;
    }

    //! \brief Whether a degree is odd. \param[in] degree The degree, not negative. \return Whether it is.
    [[nodiscard]] constexpr bool odd(std::int64_t degree) noexcept
    {
      return (degree % 2) != 0;
    }

    //! \brief A degree difference as an exponent. \param[in] difference The difference, not negative.
    //! \return It, unsigned.
    [[nodiscard]] constexpr std::uint64_t exponent(std::int64_t difference) noexcept
    {
      return static_cast<std::uint64_t>(difference);
    }
  } // namespace detail

  /*!
   * \brief Division with remainder over a field: `a = q · b + r`, `deg r < deg b`.
   * \param[in] a The dividend.
   * \param[in] b The divisor, nonzero, over `a`'s ring; its leading coefficient a unit when `deg a ≥ deg b`.
   * \return `q` and `r`; `0` and `a` when `deg a < deg b`, which divides by nothing.
   * \throws std::domain_error when `b` is zero, the rings differ, or `deg a ≥ deg b` and `b`'s leading coefficient
   *         is not a unit.
   */
  template <field R>
  [[nodiscard]] constexpr polynomial_division<R> div_rem(const polynomial<R>& a,
                                                         const polynomial<R>& b)
  {
    a.same_ring(b);
    if (b.is_zero()) {
      throw division_by_zero {"polynomial: division by zero"};
    }
    const std::vector<R>& divisor {b.coefficients()};
    const std::size_t     n       {divisor.size()};
    if (a.coefficients().size() < n) {
      return {detail::zero_like(a), a};
    }
    const R        inverse {b.one() / b.leading()};
    std::vector<R> r       {a.coefficients()};
    std::vector<R> q(r.size() - n + 1, a.zero());
    for (std::size_t i {q.size()}; i > 0; --i) {
      const std::size_t at {i - 1};
      const R           c  {r[at + n - 1] * inverse};
      for (std::size_t j {0}; j + 1 < n; ++j) {
        r[at + j] -= c * divisor[j];
      }
      q[at] = c;
    }
    r.resize(n - 1, a.zero());
    return {polynomial<R> {std::move(q), a.context()}, polynomial<R> {std::move(r), a.context()}};
  }

  //! \brief The quotient over a field. \param[in] a,b The dividend and the divisor. \return `q`.
  //! \throws std::domain_error as \ref div_rem does.
  template <field R>
  [[nodiscard]] constexpr polynomial<R> operator/(const polynomial<R>& a,
                                                  const polynomial<R>& b)
  {
    return div_rem(a, b).quotient;
  }

  //! \brief The remainder over a field. \param[in] a,b The dividend and the divisor. \return `r`.
  //! \throws std::domain_error as \ref div_rem does.
  template <field R>
  [[nodiscard]] constexpr polynomial<R> operator%(const polynomial<R>& a,
                                                  const polynomial<R>& b)
  {
    return div_rem(a, b).remainder;
  }

  /*!
   * \brief Pseudo-division over any ring: `lc(b)^(deg a − deg b + 1) · a = q · b + r`, `deg r < deg b`; when
   *        `deg a < deg b`, `q = 0` and `r = a`.
   * \param[in] a The dividend.
   * \param[in] b The divisor, nonzero, over `a`'s ring.
   * \return `q` and `r`.
   * \throws std::domain_error when `b` is zero or the rings differ.
   */
  template <ring R>
  [[nodiscard]] constexpr polynomial_division<R> pseudo_div_rem(const polynomial<R>& a,
                                                                const polynomial<R>& b)
  {
    a.same_ring(b);
    if (b.is_zero()) {
      throw division_by_zero {"polynomial: division by zero"};
    }
    const std::vector<R>& divisor {b.coefficients()};
    const std::size_t     n       {divisor.size()};
    if (a.coefficients().size() < n) {
      return {detail::zero_like(a), a};
    }
    const R&       lead {divisor.back()};
    std::vector<R> r    {a.coefficients()};
    std::vector<R> q(r.size() - n + 1, a.zero());
    // Each step: q ← lc · q + c · x^at and r ← lc · r − c · x^at · b, c the top coefficient of r.
    for (std::size_t i {q.size()}; i > 0; --i) {
      const std::size_t at {i - 1};
      const R           c  {r[at + n - 1]};
      for (std::size_t k {at + 1}; k < q.size(); ++k) {
        q[k] *= lead;
      }
      q[at] = c;
      for (std::size_t j {0}; j + 1 < at + n; ++j) {
        r[j] *= lead;
      }
      for (std::size_t j {0}; j + 1 < n; ++j) {
        r[at + j] -= c * divisor[j];
      }
    }
    r.resize(n - 1, a.zero());
    return {polynomial<R> {std::move(q), a.context()}, polynomial<R> {std::move(r), a.context()}};
  }

  //! \brief The derivative. \param[in] p The polynomial. \return `p′`.
  template <ring R>
  [[nodiscard]] constexpr polynomial<R> derivative(const polynomial<R>& p)
  {
    const std::vector<R>& c {p.coefficients()};
    std::vector<R>        out;
    out.reserve(c.size());
    for (std::size_t k {1}; k < c.size(); ++k) {
      out.push_back(ring_traits<R>::from_integer(integer {k}, p.context()) * c[k]);
    }
    return polynomial<R> {std::move(out), p.context()};
  }

  /*!
   * \brief The composition `p(q)`, by Horner's rule.
   * \param[in] p The outer polynomial.
   * \param[in] q The inner polynomial, over `p`'s ring.
   * \return `p(q(x))`.
   * \throws std::domain_error when the rings differ.
   */
  template <ring R>
  [[nodiscard]] constexpr polynomial<R> compose(const polynomial<R>& p,
                                                const polynomial<R>& q)
  {
    p.same_ring(q);
    polynomial<R> out {detail::zero_like(p)};
    for (std::size_t k {p.coefficients().size()}; k > 0; --k) {
      out  = out * q;
      out += polynomial<R> {std::vector<R> {p.coefficients()[k - 1]}, p.context()};
    }
    return out;
  }

  //! \brief The polynomial made monic, divided by its leading coefficient. \param[in] p The polynomial; its leading
  //!        coefficient a unit. \return It, monic; zero for zero. \throws std::domain_error when the leading
  //!        coefficient is not a unit.
  template <field R>
  [[nodiscard]] constexpr polynomial<R> monic(const polynomial<R>& p)
  {
    if (p.is_zero()) {
      return p;
    }
    return p * (p.one() / p.leading());
  }

  //! \brief The content over the integers: the GCD of the coefficients, never negative. \param[in] p The polynomial.
  //! \return It, 0 for zero.
  [[nodiscard]] constexpr integer content(const polynomial<integer>& p)
  {
    integer g;
    for (const integer& c : p.coefficients()) {
      g = gcd(g, c);
    }
    return g;
  }

  /*!
   * \brief The content over the rationals: the positive rational whose quotient has coprime integer coefficients,
   *        the GCD of the numerators over the LCM of the denominators.
   * \param[in] p The polynomial.
   * \return It, 0 for zero.
   */
  [[nodiscard]] constexpr rational content(const polynomial<rational>& p)
  {
    integer numerators;
    integer denominators {1};
    for (const rational& c : p.coefficients()) {
      numerators   = gcd(numerators, c.numerator());
      denominators = lcm(denominators, c.denominator());
    }
    return rational {numerators, denominators};
  }

  //! \brief The primitive part over the integers, `p / content(p)`: coprime coefficients, the sign kept.
  //! \param[in] p The polynomial. \return It; zero for zero.
  [[nodiscard]] constexpr polynomial<integer> primitive_part(const polynomial<integer>& p)
  {
    if (p.is_zero()) {
      return p;
    }
    return detail::divide_exact(p, content(p));
  }

  //! \brief The primitive part over the rationals, `p / content(p)`: coprime integer coefficients, the sign kept.
  //! \param[in] p The polynomial. \return It; zero for zero.
  [[nodiscard]] constexpr polynomial<rational> primitive_part(const polynomial<rational>& p)
  {
    if (p.is_zero()) {
      return p;
    }
    return p * (rational {1} / content(p));
  }

  namespace detail {
    /*!
     * \brief The GCD of two primitive integer polynomials by the subresultant sequence (Cohen's algorithm 3.3.1).
     * \param[in] u,v The polynomials, primitive, nonzero, `deg u ≥ deg v`.
     * \return The GCD, primitive, its leading coefficient positive.
     */
    [[nodiscard]] constexpr polynomial<integer> subresultant_gcd(polynomial<integer> u,
                                                                 polynomial<integer> v)
    {
      integer g {1};
      integer h {1};
      while (true) {
        const std::uint64_t       delta {exponent(u.degree() - v.degree())};
        const polynomial<integer> r     {pseudo_div_rem(u, v).remainder};
        if (r.is_zero()) {
          break;
        }
        if (r.degree() == 0) {
          return polynomial<integer> {1};
        }
        u = std::move(v);
        v = divide_exact(r, g * pow(h, delta));
        g = u.leading();
        h = pow(g, delta) * h / pow(h, delta);
      }
      return positive_leading(primitive_part(v));
    }
  } // namespace detail

  /*!
   * \brief The greatest common divisor over the integers, its leading coefficient positive: the GCD of the contents
   *        times that of the primitive parts, by the subresultant sequence while the smaller degree is below 8, by
   *        Brown's multimodular method from it (exact, see \ref algebraical/poly/modular.hpp; 180 times faster at degree
   *        200); `gcd(a, 0)` is `±a`.
   * \param[in] a,b The polynomials.
   * \return The GCD; zero when both are.
   */
  [[nodiscard]] constexpr polynomial<integer> gcd(const polynomial<integer>& a,
                                                  const polynomial<integer>& b)
  {
    if (a.is_zero()) {
      return detail::positive_leading(b);
    }
    if (b.is_zero()) {
      return detail::positive_leading(a);
    }
    const integer       d {gcd(content(a), content(b))};
    polynomial<integer> u {primitive_part(a)};
    polynomial<integer> v {primitive_part(b)};
    if (u.degree() < v.degree()) {
      std::swap(u, v);
    }
    if (v.degree() >= detail::modular_gcd_degree) {
      return detail::positive_leading(detail::modular_gcd(u, v)) * d;
    }
    return detail::subresultant_gcd(std::move(u), std::move(v)) * d;
  }

  /*!
   * \brief The greatest common divisor over the rationals, monic: the GCD over the integers of the primitive parts.
   * \param[in] a,b The polynomials.
   * \return The GCD; zero when both are.
   */
  [[nodiscard]] constexpr polynomial<rational> gcd(const polynomial<rational>& a,
                                                   const polynomial<rational>& b)
  {
    const polynomial<rational> a_part {primitive_part(a)};
    const polynomial<rational> b_part {primitive_part(b)};
    std::vector<integer>       as;
    for (const rational& c : a_part.coefficients()) {
      as.push_back(c.numerator());
    }
    std::vector<integer> bs;
    for (const rational& c : b_part.coefficients()) {
      bs.push_back(c.numerator());
    }
    const polynomial<integer> common {gcd(polynomial<integer> {std::move(as)}, polynomial<integer> {std::move(bs)})};
    std::vector<rational>     out;
    for (const integer& c : common.coefficients()) {
      out.emplace_back(c);
    }
    return monic(polynomial<rational> {std::move(out)});
  }

  /*!
   * \brief The greatest common divisor over a field, monic, by Euclid's algorithm.
   * \param[in] a,b The polynomials, over one ring. \param[in] stop Polled at each remainder.
   * \return The GCD; zero when both are.
   * \throws std::domain_error when the rings differ or a remainder's leading coefficient is not a unit.
   * \throws algebraical::stopped when `stop` is set.
   */
  template <field R>
  [[nodiscard]] constexpr polynomial<R> gcd(polynomial<R> a,
                                            polynomial<R> b,
                                            stop_flag     stop = nullptr)
  {
    a.same_ring(b);
    while (!b.is_zero()) {
      algebraical::detail::throw_if_stopped(stop);
      polynomial<R> r {div_rem(a, b).remainder};
      a = std::move(b);
      b = std::move(r);
    }
    return monic(a);
  }

  /*!
   * \brief The GCD over a field and Bézout's coefficients, by the extended Euclidean algorithm: `s · a + t · b = g`,
   *        `g` monic, `deg s < deg b − deg g` and `deg t < deg a − deg g`, but when `a` and `b` are associates (one a
   *        unit times the other), where `s = 0` and `t = 1 / lc(b)`; when `b` is zero, `t = 0` and `s = 1 / lc(a)`.
   * \param[in] a,b The polynomials, over one ring.
   * \return `g`, `s` and `t`; all zero but `s = 1` when both are zero.
   * \throws std::domain_error when the rings differ or a remainder's leading coefficient is not a unit.
   */
  template <field R>
  [[nodiscard]] constexpr polynomial_bezout<R> gcdext(const polynomial<R>& a,
                                                      const polynomial<R>& b)
  {
    a.same_ring(b);
    polynomial<R> r0 {a};
    polynomial<R> r1 {b};
    polynomial<R> s0 {detail::one_like(a)};
    polynomial<R> s1 {detail::zero_like(a)};
    polynomial<R> t0 {detail::zero_like(a)};
    polynomial<R> t1 {detail::one_like(a)};
    while (!r1.is_zero()) {
      polynomial_division<R> step {div_rem(r0, r1)};
      r0 = std::exchange(r1, std::move(step.remainder));
      s0 = std::exchange(s1, s0 - (step.quotient * s1));
      t0 = std::exchange(t1, t0 - (step.quotient * t1));
    }
    if (r0.is_zero()) {
      return {std::move(r0), std::move(s0), std::move(t0)};
    }
    const R scale {a.one() / r0.leading()};
    return {r0 * scale, s0 * scale, t0 * scale};
  }

  /*!
   * \brief The resultant over the integers, the determinant of the Sylvester matrix, zero exactly when `a` and `b`
   *        have a common factor: by the subresultant sequence (Cohen's algorithm 3.3.7) while the smaller degree is
   *        below 8, by the multimodular method from it (Euclid's recurrence modulo primes below 2^62, as many as
   *        Hadamard's bound needs: exact, 8 times faster at degree 100).
   * \param[in] a,b The polynomials.
   * \return `res(a, b)`; 0 when either is zero, 1 when both are nonzero constants.
   */
  [[nodiscard]] constexpr integer resultant(const polynomial<integer>& a,
                                            const polynomial<integer>& b)
  {
    if (a.is_zero() || b.is_zero()) {
      return integer {};
    }
    if (std::min(a.degree(), b.degree()) >= detail::modular_resultant_degree) {
      return detail::multimodular_resultant(a, b);
    }
    const integer       t    {pow(content(a), detail::exponent(b.degree())) *
                              pow(content(b), detail::exponent(a.degree()))};
    polynomial<integer> u    {primitive_part(a)};
    polynomial<integer> v    {primitive_part(b)};
    integer             sign {1};
    if (u.degree() < v.degree()) {
      std::swap(u, v);
      if (detail::odd(u.degree()) && detail::odd(v.degree())) {
        sign = -sign;
      }
    }
    integer g {1};
    integer h {1};
    while (v.degree() > 0) {
      const std::uint64_t delta {detail::exponent(u.degree() - v.degree())};
      if (detail::odd(u.degree()) && detail::odd(v.degree())) {
        sign = -sign;
      }
      const polynomial<integer> r {pseudo_div_rem(u, v).remainder};
      u = std::move(v);
      v = detail::divide_exact(r, g * pow(h, delta));
      g = u.leading();
      h = pow(g, delta) * h / pow(h, delta);
    }
    if (v.is_zero()) {
      return integer {};
    }
    const std::uint64_t m {detail::exponent(u.degree())};
    return sign * t * (pow(v.leading(), m) * h / pow(h, m));
  }

  /*!
   * \brief The resultant over a field, by Euclid's algorithm: `res(a, b) = (−1)^(deg a · deg b) · lc(b)^(deg a −
   *        deg r) · res(b, r)` for `r = a mod b`, and `res(a, c) = c^(deg a)` for a constant `c`.
   * \param[in] a,b The polynomials, over one ring.
   * \return `res(a, b)`; zero when either is zero, one when both are nonzero constants.
   * \throws std::domain_error when the rings differ or a remainder's leading coefficient is not a unit.
   */
  template <field R>
  [[nodiscard]] constexpr R resultant(polynomial<R> a,
                                      polynomial<R> b)
  {
    a.same_ring(b);
    if (a.is_zero() || b.is_zero()) {
      return a.zero();
    }
    R result {a.one()};
    while (b.degree() > 0) {
      polynomial<R> r {div_rem(a, b).remainder};
      if (r.is_zero()) {
        return a.zero();
      }
      if (detail::odd(a.degree()) && detail::odd(b.degree())) {
        result = -result;
      }
      result = result * detail::power(b.leading(), detail::exponent(a.degree() - r.degree()), a.one());
      a      = std::move(b);
      b      = std::move(r);
    }
    return result * detail::power(b.leading(), detail::exponent(a.degree()), a.one());
  }

  /*!
   * \brief The discriminant `(−1)^(n(n − 1)/2) · res(p, p′) / lc(p)`, `p′` taken of formal degree `n − 1` (so that
   *        over `GF(q)` with `q` dividing `n` it is `lc(p)^(2n − 2)` times the product of the squared differences of
   *        the roots, as in characteristic 0); zero exactly when `p` has a repeated root.
   * \param[in] p The polynomial, over the integers or a field.
   * \return The discriminant; zero for a constant.
   * \throws std::domain_error over residues when the leading coefficient is not a unit.
   */
  template <ring R>
  requires std::same_as<R, integer> || field<R>
  [[nodiscard]] constexpr R discriminant(const polynomial<R>& p)
  {
    const std::int64_t n {p.degree()};
    if (n < 1) {
      return p.zero();
    }
    const polynomial<R> slope {derivative(p)};
    R                   value {resultant(p, slope)};
    if constexpr (!std::same_as<R, integer>) {
      // In characteristic q dividing n, p′ falls below its formal degree n − 1: res over that degree is
      // lc(p)^(n − 1 − deg p′) times the one over its true degree.
      const std::int64_t below {n - 1 - std::max<std::int64_t>(slope.degree(), 0)};
      value = value * detail::power(p.leading(), detail::exponent(below), p.one());
    }
    if ((n % 4) >= 2) { // (−1)^(n(n − 1)/2), odd when n ≡ 2 or 3 (mod 4), without the product
      value = -value;
    }
    return value / p.leading();
  }
} // namespace algebraical

#endif // ALGEBRAICAL_POLY_FUNCTIONS_HPP
