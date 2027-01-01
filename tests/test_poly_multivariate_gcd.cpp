// Exact division and GCDs of sparse multivariate polynomials: quotients checked by products, inexact divisions by
// a monomial or a coefficient, the content and primitive part, GCDs over the integers (heuristic, the heuristic's
// failures, the primitive remainder sequence alone), the rationals and prime fields (small, by the remainder sequence;
// of word size, by Zippel's method, its failed draws and its fallback; exponents past 2^32, and the refusal where a
// dense form cannot be made), checked against known factors and by the coprimality of the cofactors, and the errors.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <span>
#include <stdexcept>
#include <vector>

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
    // A quotient term past the dividend's degree in a variable: over an integral domain x + y^(2^63 − 1) does not
    // divide xy, said before a pending product passes the exponents' limit (over Z/nZ degrees need not add).
    if constexpr (!algebraical::residue_ring<R>) {
      const std::vector<std::uint64_t> top   {0, (std::uint64_t {1} << 63U) - 1, 0};
      const mpolynomial<R>             far_y {mpolynomial<R>::from_terms(3, {{.exponents = top, .coefficient = one.leading_coefficient()}},
                                                                         r.context, r.order)};
      EXPECT(!divide_if_exact(x * y, x + far_y).has_value() && !divide_if_exact(x * y, far_y + x).has_value());
    }
    EXPECT_THROWS(static_cast<void>(divide_if_exact(a, r.zero())), algebraical::division_by_zero);
    EXPECT_THROWS(static_cast<void>(divide_if_exact(a, mpolynomial<R>::variable(0, 2, r.context, r.order))),
                  std::domain_error);
  }

  using algebraical::detail::gcd_strategy;
  constexpr gcd_strategy only_prs       {.first_prime       = 0, .tries = 0};
  constexpr gcd_strategy only_heuristic {.first_prime       = 0, .tries = algebraical::detail::heuristic_tries};
  constexpr gcd_strategy one_point      {.first_prime       = 0, .tries = 1};
  // Primes from 1097 down to 1009: points and primes are often unlucky, and the primes run out.
  constexpr gcd_strategy small_primes   {.first_prime = 1101, .tries = 0};

  constexpr monomial_order orders[]     {monomial_order::lex, monomial_order::grlex, monomial_order::grevlex};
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
  const gcd_function<integer>  prs {[](const P& a, const P& b) { return algebraical::detail::integer_gcd(a, b, only_prs); }};
  const gcd_function<integer>  heuristic {
    [](const P& a, const P& b) { return algebraical::detail::integer_gcd(a, b, only_heuristic); }};
  const gcd_function<integer> small {
    [](const P& a, const P& b) { return algebraical::detail::integer_gcd(a, b, small_primes); }};
  const gcd_function<rational> q_gcd {
    [](const mpolynomial<rational>& a, const mpolynomial<rational>& b) { return gcd(a, b); }};
  const gcd_function<zmod> f_gcd {[](const mpolynomial<zmod>& a, const mpolynomial<zmod>& b) { return gcd(a, b); }};
  for (const monomial_order order : orders) {
    check_gcds(ring3<integer> {.context  = {}, .order = order}, z_gcd);
    check_gcds(ring3<integer> {.context  = {}, .order = order}, prs);
    check_gcds(ring3<integer> {.context  = {}, .order = order}, heuristic);
    check_gcds(ring3<integer> {.context  = {}, .order = order}, small);
    check_gcds(ring3<rational> {.context = {}, .order = order}, q_gcd);
    check_gcds(ring3<zmod> {.context     = integer {7}, .order = order}, f_gcd);
    check_gcds(ring3<zmod> {.context     = integer {1019}, .order = order}, f_gcd);
    check_gcds(ring3<zmod> {.context     = integer {65537}, .order = order}, f_gcd);
  }
  // Over Z the content is the GCD of the contents, the leading coefficient positive; over a field monic.
  const ring3<integer> r {.context = {}, .order = monomial_order::lex};
  const P              x {r.x(0)};
  EXPECT(gcd(x * r.c(-6) - r.c(6), x * r.c(4) + r.c(4)) == x * r.c(2) + r.c(2));
  EXPECT(algebraical::detail::integer_gcd(x * r.c(-6) - r.c(6), x * r.c(4) + r.c(4), only_prs) == x * r.c(2) + r.c(2));
  const ring3<rational>       q    {.context = {}, .order = monomial_order::grlex};
  const mpolynomial<rational> half {mpolynomial<rational>::constant(rational {1, 2}, 3, monomial_order::grlex)};
  EXPECT(gcd(q.x(0) * half + q.c(1), q.x(0) * q.c(3) + q.c(6)) == q.x(0) + q.c(2));
  EXPECT(gcd(q.x(1) * half, q.zero()) == q.x(1) && gcd(q.zero(), q.zero()).is_zero());
  // The heuristic's failures: x = 31 a root of x - 31 (either side), then a candidate dividing neither or only the
  // first; the remainder sequence then answers.
  const P x31 {x - r.c(31)};
  const P x1  {x + r.c(1)};
  EXPECT(gcd(x31, x1).is_constant() && gcd(x1, x31).is_constant());
  EXPECT(!algebraical::detail::heuristic_gcd(x31, x1, one_point).has_value() &&
         !algebraical::detail::heuristic_gcd(x1, x31, one_point).has_value());
  const P f   {P::from_univariate(polynomial<integer> {3, -3, -6}, 0, 3)};
  const P g   {P::from_univariate(polynomial<integer> {-9, 3, 4}, 0, 3)};
  const P u   {P::from_univariate(polynomial<integer> {9, -3}, 0, 3)};
  const P v   {P::from_univariate(polynomial<integer> {5, -4, 7, -8}, 0, 3)};
  EXPECT(!algebraical::detail::heuristic_gcd(f, g, one_point).has_value() && algebraical::detail::integer_gcd(f, g, one_point) == gcd(f, g));
  EXPECT(!algebraical::detail::heuristic_gcd(u, v, one_point).has_value() && algebraical::detail::integer_gcd(u, v, one_point) == gcd(u, v));
  // The shape must agree.
  EXPECT_THROWS(static_cast<void>(gcd(x, P::variable(0, 2))), std::domain_error);
}

TEST(poly_multivariate_gcd_far_roots)
{
  const gcd_function<integer> z_gcd {[](const P& a, const P& b) { return gcd(a, b); }};
  // A common root ξ/2 away: (z − c)(2z + 1) and (z − c)(2z − 1), whose least point ξ was once exactly 2c, so that the
  // missing factor read back as a content and the heuristic answered 1. In one, two and three variables, each order.
  for (const monomial_order order : orders) {
    const ring3<integer> r {.context = {}, .order = order};
    const P              x {r.x(0)};
    const P              y {r.x(1)};
    const P              z {r.x(2)};
    for (const std::int64_t c : {std::int64_t {9752}, std::int64_t {10000}, std::int64_t {20000}, std::int64_t {29999}}) {
      const P k {z - r.c(c)};
      for (const P& other : {r.c(1), y + r.c(1), (x * y) - r.c(2)}) {
        const P                a {k * ((z * r.c(2)) + r.c(1)) * other};
        const P                b {k * ((z * r.c(2)) - r.c(1)) * other};
        const std::optional<P> h {algebraical::detail::heuristic_gcd(a, b, only_heuristic)};
        EXPECT(!h.has_value() || *h == gcd(a, b));
        EXPECT(algebraical::detail::integer_gcd(a, b, only_heuristic) == gcd(a, b) && divide_if_exact(gcd(a, b), k).has_value());
        EXPECT(is_gcd(gcd(a, b), a, b, z_gcd));
      }
      const ring3<rational> q  {.context = {}, .order = order};
      const auto            kq {q.x(2) - q.c(c)};
      EXPECT(gcd(kq * ((q.x(2) * q.c(2)) + q.c(1)), kq * ((q.x(2) * q.c(2)) - q.c(1))) == kq);
    }
  }
}

TEST(poly_multivariate_gcd_high_degrees)
{
  // The monomial contents come out first, and the remainder sequence visits only the powers present: x^(10^9) costs
  // as little as x.
  const std::uint64_t billion {1000000000};
  for (const monomial_order order : orders) {
    const ring3<integer> r          {.context = {}, .order = order};
    const P              x          {r.x(0)};
    const P              y          {r.x(1)};
    const P              high       {P::from_integers(3, {{.exponents = {billion, 0, 0}, .coefficient = integer {1}}}, {}, order)};
    EXPECT(gcd(high, x) == x && gcd(high * y + (x * x), x * x * y) == x * x && gcd(high - x, x * x) == x);
    const ring3<zmod>         f     {.context = integer {7}, .order = order};
    const mpolynomial<zmod>   fx    {f.x(0)};
    const mpolynomial<zmod>   fhigh {mpolynomial<zmod>::from_integers(3, {{.exponents = {billion, 0, 0}, .coefficient = integer {1}}},
                                                                      integer {7}, order)};
    EXPECT(gcd(fhigh, fx) == fx && gcd(fhigh * f.x(1) + fx, fx * f.x(1)) == fx);
    EXPECT(gcd(pow(fx, 1000) - f.c(1), fx - f.c(1)) == fx - f.c(1));
    const ring3<rational>       q     {.context = {}, .order = order};
    const mpolynomial<rational> qhigh {mpolynomial<rational>::from_terms(
                                         3, {{.exponents = {billion, 0, 0}, .coefficient = rational {1, 2}}}, {}, order)};
    EXPECT(gcd(qhigh, q.x(0) * q.c(3)) == q.x(0));
  }
  // Modulo a word prime, a polynomial of high degree and few terms is reduced modulo the other term by term, by
  // repeated squaring, rather than written densely (a word per degree): either way round, and as the dense
  // remainders give it.
  {
    namespace d = algebraical::detail;
    using F     = mpolynomial<zmod>;
    const integer             prime                     {65537};
    const std::uint64_t       n                         {3000000};
    const F                   x                         {F::variable(0, 1, prime)};
    const F                   one                       {F::constant(zmod {integer {1}, prime}, 1)};
    const F                   high                      {F::from_integers(1, {{.exponents = {n}, .coefficient = integer {1}}}, prime) - one};
    EXPECT(gcd(high, x - one) == x - one && gcd(x - one, high) == x - one);
    const algebraical::ntheory::detail::modulus64 m     {65537};
    const F                                       f     {F::from_integers(1, {{.exponents = {5000}, .coefficient = integer {1}},
                                                                            {.exponents = {77}, .coefficient = integer {3}},
                                                                            {.exponents = {0}, .coefficient = integer {-4}}}, prime)};
    const F                              g     {(x * x * x) + (x * x) - (one + one)};
    const d::word_mpoly                  wf    {d::word_image(f, 65537)};
    const d::word_mpoly                  wg    {d::word_image(g, 65537)};
    const std::vector<algebraical::limb> dense {d::word_gcd(d::word_dense(wf, 0), d::word_dense(wg, 0), m)};
    EXPECT(d::word_univariate_gcd(wf, wg, 0, m) == dense && d::word_univariate_gcd(wg, wf, 0, m) == dense);
    EXPECT(dense.size() == 2); // x − 1
  }
  // The dense coefficients cannot hold one entry per power up to 2^63 − 1.
  const P top {P::from_integers(1, {{.exponents = {(std::uint64_t {1} << 63U) - 1}, .coefficient = integer {1}}})};
  EXPECT_THROWS(static_cast<void>(top.coefficients_in(0)), std::length_error);
  EXPECT(P {1}.coefficients_in(0).empty());
}

TEST(poly_multivariate_gcd_wide_degrees)
{
  // Exponents past 2^32, which a 32-bit size_t cannot hold, modulo a word prime: x^(2^32) − 1 and x − 1 (the GCD
  // x − 1, which a degree cut to 32 bits loses), x^(2^32 + 1) − x^3 and x^2 − 1 (x^2 − 1, x^3 past such a cut
  // degree's dense form), and x^(2^33) + 1 and x + 1 (coprime).
  using F = mpolynomial<zmod>;
  const integer       seven {7};
  const std::uint64_t wide  {std::uint64_t {1} << 32U};
  const F             x     {F::variable(0, 1, seven)};
  const F             one   {F::constant(zmod {integer {1}, seven}, 1)};
  const auto          power = [&](std::uint64_t e) {
                                return F::from_integers(1, {{.exponents = {e}, .coefficient = integer {1}}}, seven);
                              };
  EXPECT(gcd(power(wide) - one, x - one) == x - one && gcd(x - one, power(wide) - one) == x - one);
  EXPECT(gcd(power(wide + 1) - power(3), (x * x) - one) == (x * x) - one);
  EXPECT(gcd(power(2 * wide) + one, x + one) == one);
  // Past the largest vector even on a 64-bit build (2^61 words), term by term.
  EXPECT(gcd(power(std::uint64_t {1} << 61U) - one, x - one) == x - one);
  // x^(2^32 + 2) + x^5000 − 2 and x − 1: a cut degree's dense form had no room for x^5000.
  EXPECT(gcd(power(wide + 2) + power(5000) - one - one, x - one) == x - one);
  // (x^n + 2)(x − 1) and (x^n + 2)(x + 1), whose GCD x^n + 2 only dense remainders reach, in one variable and times
  // y, over Z, Q and a word prime: refused where the dense form cannot be made (everywhere past the largest vector, on
  // a 32-bit build from 2^32 on), never taken from a cut degree, which gave 1.
  const auto refused = []<class R>(std::uint64_t n, const typename mpolynomial<R>::context_type& context) {
                         bool all {true};
                         for (const std::size_t variables : {std::size_t {1}, std::size_t {2}}) {
                           const auto at = [&](std::uint64_t e) {
                                             std::vector<std::uint64_t> out(variables, 1);
                                             out[0] = e;
                                             return out;
                                           };
                           const auto ints = [&](std::int64_t a, std::int64_t b) {
                                               return mpolynomial<R>::from_integers(
                                                 variables, {{.exponents = at(n + 1), .coefficient = integer {1}},
                                                   {.exponents           = at(n), .coefficient = integer {a}},
                                                   {.exponents           = at(1), .coefficient = integer {2}},
                                                   {.exponents           = at(0), .coefficient = integer {b}}}, context);
                                             };
                           try {
                             static_cast<void>(gcd(ints(-1, -2), ints(1, 2)));
                             all = false;
                           }
                           catch (const std::length_error&) {}
                         }
                         return all;
                       };
  const auto every_ring = [&](std::uint64_t n) {
                            return refused.operator()<integer>(n, {}) && refused.operator()<rational>(n, {}) && refused.operator()<zmod>(n, seven);
                          };
  EXPECT(every_ring(std::uint64_t {1} << 62U));
  if constexpr (sizeof(std::size_t) < sizeof(std::uint64_t)) {
    EXPECT(every_ring(wide));
  }
}

TEST(poly_multivariate_gcd_sparse_divisibility)
{
  // x^(10^8) − 1 and x − 1 over Z and Q: the candidate x − 1 is confirmed from the remainder alone, not from a quotient
  // of 10^8 terms (8 GB and 15 s).
  const std::uint64_t big {100000000};
  const auto          power = [](std::uint64_t e, std::int64_t c) {
                                return P::from_terms(1, {{.exponents = {e}, .coefficient = integer {c}}});
                              };
  const P x   {P::variable(0, 1)};
  const P one {P::constant(integer {1}, 1)};
  EXPECT(gcd(power(big, 1) - one, x - one) == x - one);
  EXPECT(gcd(power(big, 1) - one, (x * x) - one) == (x * x) - one);
  EXPECT(gcd(power(big + 1, 1) + one, x + one) == x + one);
  EXPECT(gcd(power(big + 1, 1) - one, (x * x) - one) == x - one);
  using Q = mpolynomial<rational>;
  const Q qx   {Q::variable(0, 1)};
  const Q qone {Q::constant(rational {1}, 1)};
  const Q qbig {Q::from_terms(1, {{.exponents = {big}, .coefficient = rational {integer {1}, integer {3}}}})};
  EXPECT(gcd(qbig - (qone * rational {integer {1}, integer {3}}), (qx * rational {2}) - (qone * rational {2})) == qx - qone);
  // The remainder agrees with the exact division, for divisors of leading coefficient 1 or −1 whose remainders stay
  // small (the fast case), and is left to the division where they grow (x − 2) or the divisor is not monic (3x + 1).
  using algebraical::detail::divides;
  using algebraical::detail::remainder_divides;
  const std::vector<P> divisors {x - one, x + one, (x * x) + x + one, one - (x * x * x), (x * x * x * x) + one,
                                 (x * x) - x - one, x - one - one, (x * integer {3}) + one};
  const std::uint64_t  e        {6000};
  bool                 agree    {true};
  std::size_t          quick    {0};
  for (const P& h : divisors) {
    const std::vector<P> dividends {h * (power(e, 1) + power(e / 3, -5) + one), (h * (power(e, 1) + one)) + one,
                                    power(e, 1) - one, power(e + 1, 1) + one, power(e, 7) - power(12, 7)};
    for (const P& f : dividends) {
      const bool exact               {divide_if_exact(f, h).has_value()};
      agree = agree && divides(f, h, nullptr) == exact;
      const std::optional<bool> fast {remainder_divides(f, h, nullptr)};
      if (fast.has_value()) {
        ++quick;
        agree = agree && *fast == exact;
      }
    }
  }
  EXPECT(agree);
  EXPECT(quick >= 25); // the five cyclotomic-like divisors, each on its five dividends
  EXPECT(!remainder_divides(power(e, 1) - one, x - one - one, nullptr).has_value());
  EXPECT(!remainder_divides(power(e, 1) - one, (x * integer {3}) + one, nullptr).has_value());
}

TEST(poly_multivariate_gcd_coprime_sparse)
{
  // x·y^N + 1 and x + y^N are coprime: the first image, of degree 0 in x, settles it, where bound + 1 images and their
  // interpolation took 7.2 s at N = 8 000 over Z. Over Z, Q, a word prime and a small one (by the extension's images).
  const std::uint64_t n {100000};
  const auto          pair = [n]<class R>(const typename mpolynomial<R>::context_type& context, const R& one) {
                               const mpolynomial<R> f {mpolynomial<R>::from_terms(
                                                         2, {{.exponents = {1, n}, .coefficient = one}, {.exponents = {0, 0}, .coefficient = one}}, context)};
                               const mpolynomial<R> g {mpolynomial<R>::from_terms(
                                                         2, {{.exponents = {1, 0}, .coefficient = one}, {.exponents = {0, n}, .coefficient = one}}, context)};
                               return gcd(f, g) == mpolynomial<R>::constant(one, 2);
                             };
  EXPECT(pair(mpolynomial<integer>::context_type {}, integer {1}));
  EXPECT(pair(mpolynomial<rational>::context_type {}, rational {1}));
  EXPECT(pair(integer {65537}, zmod {integer {1}, integer {65537}}));
  EXPECT(pair(integer {7}, zmod {integer {1}, integer {7}}));
}

TEST(poly_multivariate_gcd_prime_field)
{
  namespace d = algebraical::detail;
  using F     = mpolynomial<zmod>;
  using T     = algebraical::monomial_term<integer>;
  // The primitive remainder sequence took two minutes over these; Zippel's method answers at once.
  const integer        p65537 {65537};
  const std::vector<T> slow_a {{.exponents = {7, 0, 6}, .coefficient = integer {33249}},
    {.exponents = {6, 0, 6}, .coefficient = integer {12248}},
    {.exponents = {6, 1, 0}, .coefficient = integer {34643}},
    {.exponents = {5, 1, 0}, .coefficient = integer {56374}},
    {.exponents = {2, 0, 4}, .coefficient = integer {18169}},
    {.exponents = {1, 3, 2}, .coefficient = integer {35688}},
    {.exponents = {1, 0, 4}, .coefficient = integer {10304}},
    {.exponents = {0, 3, 2}, .coefficient = integer {25044}}};
  const std::vector<T> slow_b {{.exponents = {6, 0, 5}, .coefficient = integer {59911}},
    {.exponents = {5, 0, 5}, .coefficient = integer {283}},
    {.exponents = {3, 3, 4}, .coefficient = integer {34456}},
    {.exponents = {2, 3, 4}, .coefficient = integer {13690}},
    {.exponents = {4, 1, 0}, .coefficient = integer {55966}},
    {.exponents = {3, 1, 0}, .coefficient = integer {61487}},
    {.exponents = {1, 3, 0}, .coefficient = integer {50451}},
    {.exponents = {0, 3, 0}, .coefficient = integer {11406}}};
  const F              sa     {F::from_integers(3, slow_a, p65537, monomial_order::grlex)};
  const F              sb     {F::from_integers(3, slow_b, p65537, monomial_order::grlex)};
  const F              root   {F::variable(0, 3, p65537, monomial_order::grlex) +
                               F::constant(zmod {integer {63312}, p65537}, 3, monomial_order::grlex)};
  EXPECT(gcd(sa, sb) == root);
  // A draw whose skeleton misses terms, either way round: the candidate fails to divide, and the next draw answers
  // (modulo 1019).
  const integer        p1019  {1019};
  const std::vector<T> miss_a {{.exponents = {2, 2, 2}, .coefficient = integer {938}},
    {.exponents = {2, 0, 1}, .coefficient = integer {270}},
    {.exponents = {1, 3, 4}, .coefficient = integer {58}},
    {.exponents = {1, 1, 3}, .coefficient = integer {486}},
    {.exponents = {1, 1, 0}, .coefficient = integer {679}},
    {.exponents = {0, 2, 2}, .coefficient = integer {407}}};
  const std::vector<T> miss_b {{.exponents = {2, 2, 4}, .coefficient = integer {440}},
    {.exponents = {2, 0, 3}, .coefficient = integer {911}},
    {.exponents = {1, 1, 2}, .coefficient = integer {136}}};
  const F              ma     {F::from_integers(3, miss_a, p1019)};
  const F              mb     {F::from_integers(3, miss_b, p1019)};
  EXPECT(d::prime_field_gcd(ma, mb, d::field_gcd_tries, nullptr) == d::prs_gcd(ma, mb, nullptr));
  EXPECT(d::prime_field_gcd(mb, ma, d::field_gcd_tries, nullptr) == d::prs_gcd(mb, ma, nullptr));
  // A draw at which Zippel's method finds no image (modulo 1013, two variables).
  const integer        p1013  {1013};
  const std::vector<T> none_a {{.exponents = {2, 4}, .coefficient = integer {50}},
    {.exponents = {2, 3}, .coefficient = integer {505}},
    {.exponents = {0, 5}, .coefficient = integer {890}},
    {.exponents = {0, 4}, .coefficient = integer {885}},
    {.exponents = {0, 3}, .coefficient = integer {94}},
    {.exponents = {0, 2}, .coefficient = integer {139}}};
  const std::vector<T> none_b {{.exponents = {1, 3}, .coefficient = integer {727}},
    {.exponents = {1, 2}, .coefficient = integer {353}},
    {.exponents = {0, 3}, .coefficient = integer {960}},
    {.exponents = {0, 2}, .coefficient = integer {545}},
    {.exponents = {0, 1}, .coefficient = integer {467}}};
  const F              na     {F::from_integers(2, none_a, p1013)};
  const F              nb     {F::from_integers(2, none_b, p1013)};
  EXPECT(d::prime_field_gcd(na, nb, d::field_gcd_tries, nullptr) == d::prs_gcd(na, nb, nullptr));
  // No draw at all: the remainder sequence.
  EXPECT(d::prime_field_gcd(ma, mb, 0, nullptr) == d::prs_gcd(ma, mb, nullptr));
  // Past the word primes the remainder sequence answers.
  const ring3<zmod> big {.context = algebraical::ntheory::next_prime(integer {algebraical::detail::word_prime_start}),
                         .order   = monomial_order::lex};
  EXPECT(gcd((big.x(0) + big.c(1)) * (big.x(1) + big.c(1)), (big.x(0) + big.c(1)) * (big.x(1) + big.c(2))) ==
         big.x(0) + big.c(1));
  // A composite modulus is refused (2 and 4 modulo 6 once gave 1, which divides neither in a sense that holds, and
  // x for 2x and 4x); modulo 1, every polynomial is zero, and so is their GCD.
  for (const integer& m : {integer {6}, integer {1027}}) {
    const ring3<zmod> r {.context = m, .order = monomial_order::lex};
    EXPECT_THROWS(static_cast<void>(gcd(r.c(2), r.c(4))), std::domain_error);
    EXPECT_THROWS(static_cast<void>(gcd(r.x(0) * r.c(2), r.x(0) * r.c(4))), std::domain_error);
  }
  const ring3<zmod> one {.context = integer {1}, .order = monomial_order::lex};
  EXPECT(gcd(one.x(0), one.x(1)).is_zero());
}

TEST(poly_multivariate_gcd_extension)
{
  namespace d = algebraical::detail;
  using F     = mpolynomial<zmod>;
  // Over GF(2) and GF(3) too few points for these degrees: Brown's dense interpolation over GF(2^17) and GF(3^11).
  for (const std::int64_t m : {std::int64_t {2}, std::int64_t {3}}) {
    const ring3<zmod> r   {.context = integer {m}, .order = monomial_order::lex};
    const F           x   {r.x(0)};
    const F           y   {r.x(1)};
    const F           z   {r.x(2)};
    const F           one {r.c(1)};
    const F           g   {(pow(x, 3) * pow(y, 2) * z) + (x * pow(z, 4)) + pow(y, 5) + one};
    const F           a   {g * ((pow(x, 2) * pow(z, 3)) + (y * pow(z, 2)) + x + one)};
    const F           b   {g * ((pow(x, 4) * y) + (pow(y, 3) * pow(z, 3)) + z + one)};
    EXPECT(gcd(a, b) == d::gcd_normal(g));
  }
  // The dense interpolation itself, over GF(101) as an fq_field, its points listed (then random).
  using Q = mpolynomial<algebraical::fq>;
  const algebraical::fq_field  f101 {integer {101}, 1};
  const ring3<algebraical::fq> r   {.context = f101, .order = monomial_order::lex};
  const Q                      x   {r.x(0)};
  const Q                      y   {r.x(1)};
  const Q                      z   {r.x(2)};
  const Q                      one {r.c(1)};
  const auto                   points = [&f101](const std::vector<std::int64_t>& values) {
                                          std::vector<algebraical::fq> listed;
                                          listed.reserve(values.size());
                                          for (const std::int64_t value : values) {
                                            listed.emplace_back(integer {value}, f101);
                                          }
                                          return d::fq_points {.field = f101, .random = algebraical::splitmix64 {1}, .listed = listed, .next = 0};
                                        };
  const std::vector<std::size_t> y_only {1};
  const std::vector<std::size_t> both   {1, 2};
  // gcd((yx + 1)(x + y), (yx + 1)(x + 2)), γ = y: the leading coefficients vanish at 0; at 2 the images are equal,
  // (2x + 1)(x + 2): unlucky after a lucky point, and before one.
  const Q h {(y * x) + one};
  for (const std::vector<std::int64_t>& order : {std::vector<std::int64_t> {0, 1, 2, 3, 4}, std::vector<std::int64_t> {2, 1, 3, 4}}) {
    d::fq_points           draw  {points(order)};
    const std::optional<Q> image {d::dense_image(h * (x + y), h * (x + r.c(2)), y, 0, y_only, draw, nullptr)};
    EXPECT(image.has_value() && *image == h);
  }
  // Only the second leading coefficient vanishes at 0, drawn twice: unlucky, then already known so.
  d::fq_points twice {points({0, 0, 2, 3})};
  EXPECT(d::dense_image((x + one) * (x + y), ((y * x) + one) * (x + y), one, 0, y_only, twice, nullptr) == std::optional<Q> {x + y});
  // One point again and again: no image, and none from the level above either.
  d::fq_points stuck  {points(std::vector<std::int64_t>(200, 5))};
  EXPECT(!d::dense_image(h * (x + y), h * (x + r.c(2)), y, 0, y_only, stuck, nullptr).has_value());
  const Q k           {x + y + z};
  EXPECT(!d::dense_image(k * (x + one), k * (x + y + r.c(2)), one, 0, both, stuck, nullptr).has_value());
  d::fq_points random {points({})};
  EXPECT(d::dense_image(k * (x + one), k * (x + y + r.c(2)), one, 0, both, random, nullptr) == std::optional<Q> {k});
  EXPECT(d::dense_image(x + y, x + r.c(2), one, 0, y_only, random, nullptr) == std::optional<Q> {one}); // coprime
  // Read back over the prime field: nothing, or a coefficient outside it.
  const algebraical::fq_field f4 {integer {2}, 2};
  EXPECT(!d::lowered(std::nullopt, integer {2}).has_value());
  EXPECT(!d::lowered(Q::constant(algebraical::fq::generator(f4), 1), integer {2}).has_value());
  EXPECT(d::lowered(Q::constant(algebraical::fq {integer {1}, f4}, 1), integer {2}) ==
         std::optional<F> {F::constant(zmod {integer {1}, integer {2}}, 1)});
}

TEST(poly_multivariate_modular_gcd)
{
  namespace d = algebraical::detail;
  using algebraical::limb;
  using modulus = algebraical::ntheory::detail::modulus64;
  const ring3<integer> r {.context = {}, .order = monomial_order::lex};
  const P              x {r.x(0)};
  const P              y {r.x(1)};
  const P              z {r.x(2)};
  const P              one {r.c(1)};
  const P              two {r.c(2)};
  const modulus        five {5};
  const d::word_mpoly  unit {d::word_image(one, 5)};
  const std::size_t    y_only[] {1};
  const std::size_t    y_and_z[] {1, 2};
  const auto           zippel = [&](const P& f, const P& g, std::span<const std::size_t> params) {
                                  d::point_source points {};
                                  return d::zippel_gcd(d::word_image(f, 5), d::word_image(g, 5), unit, 0, params, points, five, nullptr);
                                };
  // Modulo 5, y^4 − 1 vanishes at every nonzero point: a leading coefficient of either that does, at the last
  // parameter or the one before; five points in y wanted, four nonzero residues to draw.
  const P vanishing {pow(y, 4) - one};
  EXPECT(!zippel((vanishing * x) + y, x + one, y_only).has_value());
  EXPECT(!zippel(x + one, (vanishing * x) + y, y_only).has_value());
  EXPECT(!zippel((vanishing * x) + z, x + one, y_and_z).has_value());
  const P quartic {x + pow(y, 4) + one};
  EXPECT(!zippel(quartic * x, quartic * (x + one), y_only).has_value());
  EXPECT(zippel((x + y) * (x + one), (x + y) * (x + two), y_only).has_value());
  // The image from a skeleton: y and y^5 alike at every point; a leading coefficient vanishing at β^s; a GCD of
  // another degree; a degree in x the skeleton lacks; one it lacks rightly.
  const auto image = [&](const P& f, const P& g, const P& skeleton) {
                       d::point_source points {};
                       return d::sparse_image(d::word_image(f, 5), d::word_image(g, 5), unit, 0, y_only, d::word_image(skeleton, 5),
                                              points, five);
                     };
  EXPECT(!image(x + one, x + one, x + y + pow(y, 5)).has_value());
  EXPECT(!image((vanishing * x) + y, x + one, x + one).has_value());
  EXPECT(!image(x + one, (vanishing * x) + y, x + one).has_value());
  EXPECT(!image(x + one, x + one, (x * x) + one).has_value());
  const P cubic                {(x * x) + x + one};
  EXPECT(!image(cubic * (x + two), cubic * (x + r.c(3)), (x * x) + one).has_value());
  const P                 gap  {(x * x) + one};
  const std::vector<limb> ones {1, 1};
  EXPECT(image(gap * (x + two), gap * (x + r.c(3)), gap) == std::optional {ones});
  // Modulo 1009: a skeleton without the parameter's monomial fails the check equation.
  const modulus     big    {1009};
  d::point_source   points {};
  const P           shared {x + y + one};
  EXPECT(!d::sparse_image(d::word_image(shared * (x + two), 1009), d::word_image(shared * (x + r.c(3)), 1009),
                          d::word_image(one, 1009), 0, y_only, d::word_image(x + one, 1009), points, big)
         .has_value());
  // An unlucky first point: at y = α_0, x + y and x + 2y − α_0 agree, so the skeleton has degree 2 in x.
  d::point_source   probe {};
  const auto        alpha {static_cast<std::int64_t>(probe.draw(1009))};
  d::point_source   fresh {};
  EXPECT(!d::zippel_gcd(d::word_image((x + one) * (x + y), 1009),
                        d::word_image((x + one) * (x + (y * two) - r.c(alpha)), 1009), d::word_image(one, 1009), 0,
                        y_only, fresh, big, nullptr)
         .has_value());
  // Terms whose sum vanishes, a coefficient that does.
  d::word_mpoly       terms {2};
  const std::uint64_t e[]   {1, 0};
  terms.push(e, 2);
  terms.push(e, 3);
  EXPECT(d::word_combine(terms, 5).size() == 0 && d::word_image((r.c(5) * x) + one, 5).size() == 1);
  // Over the integers with the primes from 1097 down: a leading coefficient vanishing modulo 1097 (of either);
  // unlucky primes, 1093 after a lucky one and 1097 before, and 1097 dropping a term; a balanced value that repeats
  // wrongly (1 + 1097 · 1093 is 1 modulo both), the candidate dividing either; coefficients past the primes'
  // product; a leading coefficient vanishing at every point modulo 1097.
  const auto small_gcd = [](const P& a, const P& b) { return d::integer_gcd(a, b, small_primes); };
  const P    lead {((x * r.c(1097)) + one) * (x + one)};
  EXPECT(small_gcd(lead, (x + one) * (x + two)) == x + one && small_gcd((x + one) * (x + two), lead) == x + one);
  EXPECT(small_gcd((x + one) * (x + two), (x + one) * (x + r.c(1095))) == x + one);
  EXPECT(small_gcd((x + one) * (x + two), (x + one) * (x + r.c(1099))) == x + one);
  const P dropped {x + (y * r.c(1097)) + one};
  EXPECT(small_gcd(dropped * (x + two), dropped * (x + r.c(3))) == dropped);
  const P wide    {x + r.c(1199022)};
  EXPECT(small_gcd(wide * (x + one), wide * (x + two)) == wide && small_gcd(wide * (x + two), wide * (x + one)) == wide);
  const P huge    {x + P::constant(integer {1} << 200U, 3)};
  EXPECT(small_gcd(huge * (x + one), huge * (x + two)) == huge);
  EXPECT(small_gcd((pow(y, 1096) - one) * x + y, x + one) == one);
}
