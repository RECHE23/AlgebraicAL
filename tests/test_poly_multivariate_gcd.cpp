// Exact division and GCDs of sparse multivariate polynomials: quotients checked by products, inexact divisions by
// a monomial or a coefficient, the content and primitive part, GCDs over the integers (heuristic, the heuristic's
// failures, the primitive remainder sequence alone), the rationals and a prime field, checked against known
// factors and by the coprimality of the cofactors, and the errors.
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <stdexcept>

#include <algebraical/core/error.hpp>
#include <algebraical/field/zmod.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::monomial_order;
  using algebraical::mpolynomial;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::ring_traits;
  using algebraical::zmod;
  using P = mpolynomial<integer>;

  // A count the compiler cannot fold, so that the constant-evaluable calls below run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  // The variables and constants of a ring in three variables.
  template <class R>
  struct ring3
  {
    typename mpolynomial<R>::context_type context;
    monomial_order                        order;

    [[nodiscard]] mpolynomial<R> x(std::size_t i) const
    {
      return mpolynomial<R>::variable(i, opaque(3), context, order);
    }

    [[nodiscard]] mpolynomial<R> c(std::int64_t value) const
    {
      return mpolynomial<R>::constant(ring_traits<R>::from_integer(integer {value}, context), opaque(3), order);
    }

    [[nodiscard]] mpolynomial<R> zero() const
    {
      return mpolynomial<R> {opaque(3), context, order};
    }
  };

  template <class R>
  using gcd_function = std::function<mpolynomial<R>(const mpolynomial<R>&, const mpolynomial<R>&)>;

  // Whether `h` is `gcd(a, b)`: it divides both, and the cofactors' GCD is 1.
  template <class R>
  bool is_gcd(const mpolynomial<R>&  h,
              const mpolynomial<R>&  a,
              const mpolynomial<R>&  b,
              const gcd_function<R>& gcd_of)
  {
    const std::optional<mpolynomial<R>> u {divide_if_exact(a, h)};
    const std::optional<mpolynomial<R>> v {divide_if_exact(b, h)};
    return u.has_value() && v.has_value() && gcd_of(*u, *v) == mpolynomial<R>::constant(h.one(), 3, h.order());
  }

  // The GCD identities in one ring, with one GCD function, in one order.
  template <class R>
  void check_gcds(const ring3<R>&        r,
                  const gcd_function<R>& gcd_of)
  {
    const mpolynomial<R> x   {r.x(0)};
    const mpolynomial<R> y   {r.x(1)};
    const mpolynomial<R> z   {r.x(2)};
    const mpolynomial<R> one {r.c(1)};
    const mpolynomial<R> g   {pow((x * y) + (z * r.c(2)) - one, 2) + (x * z)};
    const mpolynomial<R> a   {g * (pow(x + y + z, 2) + one) * r.c(3)};
    const mpolynomial<R> b   {g * (x * z - y * y * r.c(2) + one) * r.c(2)};
    const mpolynomial<R> h   {gcd_of(a, b)};
    EXPECT(is_gcd(h, a, b, gcd_of) && divide_if_exact(h, g).has_value() && divide_if_exact(g, h).has_value());
    // Zeros, constants, coprime polynomials, a factor free of the main variable, a sparse GCD.
    EXPECT(gcd_of(r.zero(), r.zero()).is_zero() && gcd_of(r.zero(), b) == gcd_of(b, b) && gcd_of(a, r.zero()) == gcd_of(a, a));
    EXPECT(gcd_of(r.c(6), r.c(4)).is_constant() && gcd_of(x, y).is_constant() && gcd_of(x - one, x + one).is_constant());
    EXPECT(gcd_of(-(x * y) - y, (y * y * x * r.c(2)) - (y * r.c(2))) == gcd_of(y, y));
    EXPECT(is_gcd(gcd_of((x * y) + one, ((x * y) + one) * z), (x * y) + one, ((x * y) + one) * z, gcd_of));
    const mpolynomial<R> sparse {pow(x, 2) + one};
    const mpolynomial<R> p      {sparse * (x + r.c(2)) * (y - z)};
    const mpolynomial<R> q      {sparse * (x - r.c(3)) * (z - one) * x};
    EXPECT(is_gcd(gcd_of(p, q), p, q, gcd_of) && divide_if_exact(gcd_of(p, q), sparse).has_value());
    EXPECT(is_gcd(gcd_of(q, p), q, p, gcd_of) && is_gcd(gcd_of(pow(y, 3) - y, y + one), pow(y, 3) - y, y + one, gcd_of));
  }

  // The ring's division: quotients, the inexact divisions, and the errors.
  template <class R>
  void check_division(const ring3<R>& r)
  {
    const mpolynomial<R> x   {r.x(0)};
    const mpolynomial<R> y   {r.x(1)};
    const mpolynomial<R> z   {r.x(2)};
    const mpolynomial<R> one {r.c(1)};
    const mpolynomial<R> a   {pow(x + (y * r.c(2)) - z + one, 4)};
    const mpolynomial<R> b   {pow(x - y + (z * r.c(3)), 3) + one};
    const mpolynomial<R> ab  {a * b};
    EXPECT(divide_if_exact(ab, b) == std::optional {a} && divide_if_exact(ab, a) == std::optional {b});
    EXPECT(!divide_if_exact(ab + one, b).has_value() && !divide_if_exact(ab + x, b).has_value());
    EXPECT(divide_if_exact(r.zero(), b) == std::optional {r.zero()} && divide_if_exact(b, one) == std::optional {b});
    // By a monomial: exactly, and not when an exponent falls short.
    const mpolynomial<R> m {x * y * y};
    EXPECT(divide_if_exact(ab * m, m) == std::optional {ab} && !divide_if_exact(m, z).has_value());
    EXPECT(!divide_if_exact((x * y) + z, x).has_value() && !divide_if_exact(x, x * y).has_value());
    // The dividend spent while products are pending: x² = (x + 1)(x − 1) + 1.
    EXPECT(!divide_if_exact(x * x, x + one).has_value());
    EXPECT_THROWS(static_cast<void>(divide_if_exact(a, r.zero())), algebraical::division_by_zero);
    EXPECT_THROWS(static_cast<void>(divide_if_exact(a, mpolynomial<R>::variable(0, 2, r.context, r.order))),
                  std::domain_error);
  }

  constexpr monomial_order orders[] {monomial_order::lex, monomial_order::grlex, monomial_order::grevlex};
} // namespace

TEST(poly_multivariate_division)
{
  for (const monomial_order order : orders) {
    check_division(ring3<integer> {.context  = {}, .order = order});
    check_division(ring3<rational> {.context = {}, .order = order});
    check_division(ring3<zmod> {.context     = integer {7}, .order = order});
    // Over the integers a quotient's coefficient must divide exactly.
    const ring3<integer> r {.context = {}, .order = order};
    const P              a {pow(r.x(0) + r.x(1) - r.c(2), 3)};
    const P              b {r.x(0) * r.x(2) + r.c(5)};
    EXPECT(!divide_if_exact(a * b * r.c(3), b * r.c(2)).has_value());
    EXPECT(divide_if_exact(a * b * r.c(6), b * r.c(2)) == std::optional {a * r.c(3)});
  }
  // Over Q any nonzero coefficient divides; modulo 6 a leading coefficient that is no unit does not.
  const ring3<rational> q {.context = {}, .order = monomial_order::lex};
  EXPECT(divide_if_exact(q.x(0) * q.c(3), q.x(0) * q.c(2)) ==
         std::optional {mpolynomial<rational>::constant(rational {3, 2}, 3)});
  const ring3<zmod> six {.context = integer {6}, .order = monomial_order::lex};
  EXPECT_THROWS(static_cast<void>(divide_if_exact(six.x(0), six.x(0) * six.c(2))), std::domain_error);
}

TEST(poly_multivariate_content)
{
  const ring3<integer> r {.context = {}, .order = monomial_order::lex};
  const P              p {(r.x(0) * r.c(-6)) + (r.x(1) * r.c(4)) - r.c(10)};
  EXPECT(algebraical::content(p) == integer {2} && algebraical::content(r.zero()).is_zero());
  EXPECT(algebraical::primitive_part(p) == (r.x(0) * r.c(3)) - (r.x(1) * r.c(2)) + r.c(5));
  EXPECT(algebraical::primitive_part(-p) == algebraical::primitive_part(p) && algebraical::primitive_part(r.zero()).is_zero());
}

TEST(poly_multivariate_gcd)
{
  const gcd_function<integer>  z_gcd {[](const P& a, const P& b) { return gcd(a, b); }};
  const gcd_function<integer>  prs {[](const P& a, const P& b) { return algebraical::detail::integer_gcd(a, b, 0); }};
  const gcd_function<rational> q_gcd {
    [](const mpolynomial<rational>& a, const mpolynomial<rational>& b) { return gcd(a, b); }};
  const gcd_function<zmod> f_gcd {[](const mpolynomial<zmod>& a, const mpolynomial<zmod>& b) { return gcd(a, b); }};
  for (const monomial_order order : orders) {
    check_gcds(ring3<integer> {.context  = {}, .order = order}, z_gcd);
    check_gcds(ring3<integer> {.context  = {}, .order = order}, prs);
    check_gcds(ring3<rational> {.context = {}, .order = order}, q_gcd);
    check_gcds(ring3<zmod> {.context     = integer {7}, .order = order}, f_gcd);
  }
  // Over Z the content is the GCD of the contents, the leading coefficient positive; over a field monic.
  const ring3<integer> r {.context = {}, .order = monomial_order::lex};
  const P              x {r.x(0)};
  EXPECT(gcd(x * r.c(-6) - r.c(6), x * r.c(4) + r.c(4)) == x * r.c(2) + r.c(2));
  EXPECT(algebraical::detail::integer_gcd(x * r.c(-6) - r.c(6), x * r.c(4) + r.c(4), 0) == x * r.c(2) + r.c(2));
  const ring3<rational>       q    {.context = {}, .order = monomial_order::grlex};
  const mpolynomial<rational> half {mpolynomial<rational>::constant(rational {1, 2}, 3, monomial_order::grlex)};
  EXPECT(gcd(q.x(0) * half + q.c(1), q.x(0) * q.c(3) + q.c(6)) == q.x(0) + q.c(2));
  EXPECT(gcd(q.x(1) * half, q.zero()) == q.x(1) && gcd(q.zero(), q.zero()).is_zero());
  // The heuristic's failures: x = 31 a root of x - 31 (either side), then a candidate dividing neither or only the
  // first; the remainder sequence then answers.
  const P x31 {x - r.c(31)};
  const P x1  {x + r.c(1)};
  EXPECT(gcd(x31, x1).is_constant() && gcd(x1, x31).is_constant());
  const P f   {P::from_univariate(polynomial<integer> {3, -3, -6}, 0, 3)};
  const P g   {P::from_univariate(polynomial<integer> {-9, 3, 4}, 0, 3)};
  const P u   {P::from_univariate(polynomial<integer> {9, -3}, 0, 3)};
  const P v   {P::from_univariate(polynomial<integer> {5, -4, 7, -8}, 0, 3)};
  EXPECT(!algebraical::detail::heuristic_gcd(f, g, 1).has_value() && algebraical::detail::integer_gcd(f, g, 1) == gcd(f, g));
  EXPECT(!algebraical::detail::heuristic_gcd(u, v, 1).has_value() && algebraical::detail::integer_gcd(u, v, 1) == gcd(u, v));
  // The shape must agree.
  EXPECT_THROWS(static_cast<void>(gcd(x, P::variable(0, 2))), std::domain_error);
}
