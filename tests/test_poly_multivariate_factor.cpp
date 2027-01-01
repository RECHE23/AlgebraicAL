// The factorisation of multivariate polynomials over the integers, the rationals and prime fields: known
// factorisations (the content and its sign, the variables that divide, the content in the main variable, the
// square-free parts, the univariate parts, irreducible polynomials), every product checked against the polynomial;
// the main variable's choice; the lifting's paths forced through a point (an image that splits further, so that
// Wang's lifting fails and the series' recombination finds the factors) and through a prime too small (whose factors
// do not multiply back); the stop flag. Over prime fields: characteristic p (p-th powers, parts merged), Kronecker's
// substitution when no point serves, the recombination forced through a point. Exponents past 2^32: a multiplicity
// of 2^32, and the refusal where a dense form cannot be made.
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/core/error.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::mpolynomial;
  using algebraical::mpolynomial_factorization;
  using algebraical::polynomial;
  using algebraical::rational;
  using P = mpolynomial<integer>;
  using Q = mpolynomial<rational>;

  // A count the compiler cannot fold, so that the constant-evaluable calls below run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t copy {n};
    return copy;
  }

  // The factorisation as text, "unit * (f)^m * …", and whether it multiplies back to p.
  template <class R>
  std::string text(const mpolynomial<R>&                  p,
                   const mpolynomial_factorization<R>&    f)
  {
    mpolynomial<R> product {mpolynomial<R>::constant(f.unit, p.variables(), p.order())};
    std::string    out     {f.unit.to_string()};
    for (const auto& g : f.factors) {
      out    += " * (" + g.factor.to_string() + ")^" + std::to_string(g.multiplicity);
      product = product * pow(g.factor, g.multiplicity);
    }
    return product == p ? out : "not a factorisation";
  }

  struct variables
  {
    P x;
    P y;
    P z;
    P one;
  };

  variables three()
  {
    const std::size_t n {opaque(3)};
    return {.x = P::variable(0, n), .y = P::variable(1, n), .z = P::variable(2, n), .one = P::constant(integer {1}, n)};
  }
} // namespace

TEST(poly_multivariate_factor_integers)
{
  const auto [x, y, z, one] {three()};
  const P two    {one + one};
  const P three_ {two + one};
  EXPECT_EQ(text(x * x - y * y, factor(x * x - y * y)), std::string {"1 * (x1 + x2)^1 * (x1 - x2)^1"});
  EXPECT_EQ(text(x * x + y * y, factor(x * x + y * y)), std::string {"1 * (x1^2 + x2^2)^1"});
  // The content, the variables that divide and the square-free parts.
  const P a {two * (x * y + one) * (x - y * z) * (x - y * z) * z * z};
  EXPECT_EQ(text(a, factor(a)), std::string {"2 * (x3)^2 * (x1 - x2*x3)^2 * (x1*x2 + 1)^1"});
  const P b {-three_ * (x * x + y + z) * (x + y * y + z)};
  EXPECT_EQ(text(b, factor(b)), std::string {"-3 * (x1 + x2^2 + x3)^1 * (x1^2 + x2 + x3)^1"});
  const P c {pow(x + y + z + one, 3) * (x - y)};
  EXPECT_EQ(text(c, factor(c)), std::string {"1 * (x1 + x2 + x3 + 1)^3 * (x1 - x2)^1"});
  // Multiplicities 1 and 3 with none of 2, in a polynomial whose content in the main variable is not constant.
  const P d {(y + one) * (y * y + z) * pow(x * y + z + one, 3) * (x + z)};
  EXPECT_EQ(text(d, factor(d)), std::string {"1 * (x1 + x3)^1 * (x2 + 1)^1 * (x1*x2 + x3 + 1)^3 * (x2^2 + x3)^1"});
  // Irreducible: the image at the origin is not square-free, or the leading coefficient vanishes there.
  EXPECT_EQ(text(x * x - y, factor(x * x - y)), std::string {"1 * (x1^2 - x2)^1"});
  EXPECT_EQ(text(y * x * x + x + one, factor(y * x * x + x + one)), std::string {"1 * (x1^2*x2 + x1 + 1)^1"});
  EXPECT_EQ(text(pow(x, 4) + pow(y, 4), factor(pow(x, 4) + pow(y, 4))), std::string {"1 * (x1^4 + x2^4)^1"});
  const P e {pow(x, 4) - pow(y, 4)};
  EXPECT_EQ(text(e, factor(e)), std::string {"1 * (x1 + x2)^1 * (x1 - x2)^1 * (x1^2 + x2^2)^1"});
  // Lifted at y = a ≠ 0, the origin's image x² not square-free: the factors, sparse in y, are dense in y − a, which
  // the lifting's series in y − a keep at a cost quadratic in the degree (audit A-17).
  const P sparse {x * x - pow(y, 300)};
  EXPECT_EQ(text(sparse, factor(sparse)), std::string {"1 * (x1 + x2^150)^1 * (x1 - x2^150)^1"});
  const P mixed  {(x * x - pow(y, 41) + one) * (x + pow(y, 17) * z)};
  EXPECT_EQ(text(mixed, factor(mixed)), std::string {"1 * (x1 + x2^17*x3)^1 * (x1^2 - x2^41 + 1)^1"});
  // Three factors in three variables, their leading coefficients not constant.
  const P f {(x * x * y + y * z + one) * (x + y + z) * (x * y - z * z * z + two)};
  EXPECT_EQ(text(f, factor(f)), std::string {"1 * (x1 + x2 + x3)^1 * (x1*x2 - x3^3 + 2)^1 * (x1^2*x2 + x2*x3 + 1)^1"});
  const P g {pow(x, 5) * y + three_ * x * pow(z, 4) - y * z + two};
  const P h {pow(y, 4) - x * z * z + pow(x, 3) * y * z - one};
  const P k {x * y * z + pow(z, 3) + x - one};
  EXPECT_EQ(text(g * h * k, factor(g * h * k)).substr(0, 4), std::string {"1 * "});
  EXPECT_EQ(factor(pow(g * h, 2) * k).factors.size(), std::size_t {3});
  // A polynomial in one variable among several, and constants.
  const P u {(x * x - two) * (x + one)};
  EXPECT_EQ(text(u, factor(u)), std::string {"1 * (x1 + 1)^1 * (x1^2 - 2)^1"});
  EXPECT_EQ(text(-three_, factor(-three_)), std::string {"-3"});
  const mpolynomial_factorization<integer> zero {factor(P {opaque(3), {}})};
  EXPECT(zero.unit.is_zero() && zero.factors.empty());
  // The main variable is that of the simplest leading coefficient: here x2's (constant) though x1's degree is less.
  const P w {(x * y * y * y + x + one) * (x * z + y * y * y - one)};
  EXPECT_EQ(factor(w).factors.size(), std::size_t {2});
}

TEST(poly_multivariate_factor_rationals)
{
  const std::size_t n                            {opaque(2)};
  const Q           x                            {Q::variable(0, n)};
  const Q           y                            {Q::variable(1, n)};
  const Q           half                         {Q::constant(rational {1, 2}, n)};
  const Q           p                            {half * (x * x - y * y) * (x + half)};
  EXPECT_EQ(text(p, factor(p)), std::string {"1/2 * (x1 + 1/2)^1 * (x1 + x2)^1 * (x1 - x2)^1"});
  const mpolynomial_factorization<rational> zero {factor(Q {n, {}})};
  EXPECT(zero.unit.is_zero() && zero.factors.empty());
}

TEST(poly_multivariate_factor_forced_paths)
{
  namespace mf = algebraical::detail::mfactor;
  const auto [x, y, z, one] {three()};
  const P    two {one + one};
  const P    four {two + two};
  const auto leads = [](const P& f) {
                       return mf::factor_integer(mf::leading_in(f, 0), nullptr);
                     };
  const auto image = [](const P& f, const integer& at) {
                       return mf::univariate(f.substitute(1, at), 0);
                     };
  const auto chosen = [&image](const P& f, const integer& at, const std::vector<polynomial<integer>>& factors) {
                        const polynomial<integer> u {image(f, at)};
                        return mf::evaluation {.point        = {integer {}, at, integer {}},
                                               .image        = u,
                                               .factors      = factors,
                                               .discriminant = discriminant(u),
                                               .content      = integer {1},
                                               .separated    = true};
                      };
  const integer prime {algebraical::ntheory::next_prime(integer {1} << 80)};
  // x² − y at y = 4 splits as (x − 2)(x + 2): Wang's lifting finds no factors, nor does the recombination. With lc
  // constant and the image's content 1, the precomputed lifting is the only one tried: the other would be the same,
  // scaled; a leading coefficient in y or another content leaves the other to try.
  {
    const P f             {x * x - y};
    EXPECT(!mf::common_lifting_differs(f, 0, chosen(f, integer {4}, {polynomial<integer> {-2, 1}, polynomial<integer> {2, 1}})));
    mf::evaluation scaled {chosen(f, integer {4}, {polynomial<integer> {-2, 1}, polynomial<integer> {2, 1}})};
    scaled.content = integer {-2};
    EXPECT(mf::common_lifting_differs(f, 0, scaled));
    const P g {(y * x * x) - one};
    EXPECT(mf::common_lifting_differs(g, 0, chosen(g, integer {1}, {polynomial<integer> {-1, 1}, polynomial<integer> {1, 1}})));
  }
  {
    const P                  f {x * x - y};
    std::vector<P>           out;
    mf::factor_at(f, 0, chosen(f, integer {4}, {polynomial<integer> {-2, 1}, polynomial<integer> {2, 1}}), leads(f), prime, out,
                  nullptr);
    EXPECT(out.size() == 1 && out.front() == f);
  }
  // (x² − y)(x + y) at y = 4: three factors for two, so Wang's lifting fails; the recombination finds x + y alone,
  // then no pair among the two left.
  {
    const P        f {(x * x - y) * (x + y)};
    std::vector<P> out;
    mf::factor_at(f, 0,
                  chosen(f, integer {4},
                         {polynomial<integer> {-2, 1}, polynomial<integer> {2, 1}, polynomial<integer> {4, 1}}),
                  leads(f), prime, out, nullptr);
    EXPECT(out.size() == 2 && out[0] == x + y && out[1] == x * x - y);
  }
  // A prime too small: the factors lifted do not multiply back to f (their coefficients past it), nor does the
  // recombination find any, so f comes back whole: a product of it all the same.
  {
    const P        f {(x + y + four + four) * (x - y + four + one)};
    std::vector<P> out;
    mf::factor_at(f, 0, chosen(f, integer {}, {polynomial<integer> {8, 1}, polynomial<integer> {5, 1}}), leads(f), integer {7},
                  out, nullptr);
    EXPECT(out.size() == 1 && out.front() == f);
    // A point said to fail Wang's test: lc goes to every factor, and that lifting finds them.
    mf::evaluation unseparated {chosen(f, integer {}, {polynomial<integer> {8, 1}, polynomial<integer> {5, 1}})};
    unseparated.separated = false;
    out.clear();
    mf::factor_at(f, 0, unseparated, leads(f), prime, out, nullptr);
    EXPECT_EQ(out.size(), std::size_t {2});
  }
  // x² − 2^200·y^400: the primes tried before the proven bound (604 bits) start past twice the largest coefficient,
  // neither at 64 bits nor at the bound, and Wang's lifting modulo the first, of 202 bits, finds the factors
  // x ∓ 2^100·y^200.
  {
    const P big                          {P::from_integers(3, {{.exponents = {2, 0, 0}, .coefficient = integer {1}},
                                                             {.exponents = {0, 400, 0}, .coefficient = -(integer {1} << 200U)}})};
    const std::vector<std::size_t> sizes {mf::trial_prime_bits(big, 604)};
    EXPECT((sizes == std::vector<std::size_t> {202, 404}));
    EXPECT((mf::trial_prime_bits(x * x - y, 10) == std::vector<std::size_t> {64}));
    const mf::evaluation point {mf::choose_point(big, 0, leads(big), nullptr)};
    std::vector<P>       out;
    EXPECT(mf::lifted_at(big, 0, point, leads(big), algebraical::ntheory::next_prime(integer {1} << 202U), out, nullptr));
    EXPECT(out.size() == 2);
    EXPECT_EQ(factor(big).factors.size(), std::size_t {2});
  }
  // (yx + 2^40)(yx − 2^40 + 1) modulo a prime of 21 bits: the precomputed lifting fails, its coefficients past the
  // prime, and lc = y², not constant, leaves the lifting with lc on every factor to try (it fails too); a prime past
  // twice the coefficients finds both factors.
  {
    const integer        c     {integer {1} << 40U};
    const P              plus  {P::from_integers(3, {{.exponents = {1, 1, 0}, .coefficient = integer {1}},
                                                   {.exponents = {0, 0, 0}, .coefficient = c}})};
    const P              minus {P::from_integers(3, {{.exponents = {1, 1, 0}, .coefficient = integer {1}},
                                                   {.exponents = {0, 0, 0}, .coefficient = integer {1} - c}})};
    const P              f     {plus * minus};
    const mf::evaluation point {mf::choose_point(f, 0, leads(f), nullptr)};
    EXPECT(mf::common_lifting_differs(f, 0, point));
    std::vector<P> out;
    EXPECT(!mf::lifted_at(f, 0, point, leads(f), algebraical::ntheory::next_prime(integer {1} << 20U), out, nullptr));
    EXPECT(out.empty());
    EXPECT(mf::lifted_at(f, 0, point, leads(f), algebraical::ntheory::next_prime(integer {1} << 64U), out, nullptr));
    EXPECT_EQ(out.size(), std::size_t {2});
  }
  // y²x² − z(y + 1)² + z − 4 at (y, z) = (1, 4), the image x² − 16: at z = 4 it is (yx − 2(y + 1))(yx + 2(y + 1)), so
  // the lifting in y succeeds; in z it fails, its Diophantine equation in y having a solution with y + 1 below
  // (−y²(y + 2) / (4(y + 1))), whose series in y − 1 reaches the degree bound with an error left.
  {
    const P                   f     {(y * y * x * x) - (z * (y + one) * (y + one)) + z - four};
    const integer             at    {4};
    const polynomial<integer> u     {mf::univariate(f.substitute(1, integer {1}).substitute(2, at), 0)};
    const mf::evaluation      point {.point        = {integer {}, integer {1}, at},
                                     .image        = u,
                                     .factors      = {polynomial<integer> {-4, 1}, polynomial<integer> {4, 1}},
                                     .discriminant = discriminant(u),
                                     .content      = integer {1},
                                     .separated    = false};
    const std::vector<algebraical::zmod> at_prime {algebraical::zmod {integer {}, prime}, algebraical::zmod {integer {1}, prime},
                                                   algebraical::zmod {at, prime}};
    EXPECT(!mf::wang(mf::common_lifting(f, 0, point, prime, at_prime), 0, at_prime, nullptr).has_value());
    std::vector<P> out;
    mf::factor_at(f, 0, point, leads(f), prime, out, nullptr);
    EXPECT(out.size() == 1 && out.front() == f);
  }
  // The subsets of two among four, in order, then none.
  {
    // A factor of lc that is 1 everywhere: no point passes Wang's test, so all nine are drawn.
    const P                                         f    {(x + y) * (x - y + one)};
    const mpolynomial_factorization<integer>        fake {.unit = integer {1}, .factors = {{.factor = one, .multiplicity = 1}}};
    const mf::evaluation                            at   {mf::choose_point(f, 0, fake, nullptr)};
    EXPECT(!at.separated);
    EXPECT_EQ(at.factors.size(), std::size_t {2});
  }
  {
    // A leading coefficient that is not constant: Wang's precomputation shares it out.
    const P                                         f {(x * y + z + one) * (x * z - y + one + one + one)};
    const mpolynomial_factorization<integer>        r {factor(f)};
    EXPECT_EQ(r.factors.size(), std::size_t {2});
    P product                                         {one};
    for (const algebraical::mpolynomial_factor<integer>& t : r.factors) {
      product = product * t.factor;
    }
    EXPECT(product == f);
  }
  EXPECT_EQ(mf::prime_above(integer {10}, integer {11 * 13}), integer {17});
  EXPECT_EQ(mf::prime_above(integer {10}, integer {1}), integer {11});
  std::vector<std::size_t> subset {0, 1};
  std::size_t              count  {1};
  while (mf::next_subset(subset, 4)) {
    ++count;
  }
  EXPECT_EQ(count, std::size_t {6});
}

TEST(poly_multivariate_factor_stop)
{
  const auto [x, y, z, one] {three()};
  std::atomic<bool> stop {true};
  const P           f    {(x * y + z + one) * (x + y * z)};
  EXPECT_THROWS(static_cast<void>(factor(f, &stop)), algebraical::stopped);
}

namespace {
  using algebraical::zmod;
  using Z = mpolynomial<zmod>;

  struct field_variables
  {
    Z x;
    Z y;
    Z z;
    Z one;
  };

  field_variables three(long prime)
  {
    const integer     m {prime};
    const std::size_t n {opaque(3)};
    return {.x = Z::variable(0, n, m), .y = Z::variable(1, n, m), .z = Z::variable(2, n, m), .one = Z::constant(zmod {integer {1}, m}, n)};
  }

  // The factors' total degrees and multiplicities, in order, or nothing when they do not multiply back.
  std::vector<std::size_t> shape(const Z& p)
  {
    const mpolynomial_factorization<zmod> f {factor(p)};
    std::vector<std::size_t>              out;
    if (text(p, f) == "not a factorisation") {
      return out;
    }
    for (const auto& g : f.factors) {
      out.push_back(static_cast<std::size_t>(g.factor.total_degree()));
      out.push_back(g.multiplicity);
    }
    return out;
  }
} // namespace

TEST(poly_multivariate_factor_prime_fields)
{
  namespace mf = algebraical::detail::mfactor;
  using sizes  = std::vector<std::size_t>;
  {
    // Variables that divide, a power, a leading coefficient that vanishes at the origin.
    const auto [x, y, z, one] {three(7)};
    EXPECT_EQ(shape((x * x - y) * pow(x + y, 3) * (x * z + y * y + one) * (x * x * y + z)), (sizes {1, 3, 2, 1, 2, 1, 3, 1}));
    EXPECT_EQ(shape(y * z * (x * x + y)), (sizes {1, 1, 1, 1, 2, 1}));
    EXPECT_EQ(shape(x * x * x), (sizes {1, 3}));
  }
  {
    // Characteristic 2 and 3: a p-th power, whose derivatives all vanish, and the parts Yun leaves behind, merged
    // with those it finds; a factor whose derivative in x vanishes; a content in x.
    const auto [x, y, z, one] {three(3)};
    EXPECT_EQ(shape(pow(x + y, 4) * (x * x + y)), (sizes {1, 4, 2, 1}));
    EXPECT_EQ(shape(x * x * x - y), (sizes {3, 1}));
    EXPECT_EQ(shape((y + one) * (x + y) * (x + z)), (sizes {1, 1, 1, 1, 1, 1}));
    const auto [a, b, c, unit] {three(2)};
    EXPECT_EQ(shape(pow(a * a * b + c, 2) * (a + b)), (sizes {1, 1, 3, 2}));
  }
  {
    // A polynomial in x alone among three variables, its content y + 2 in x.
    const auto [x, y, z, one] {three(5)};
    EXPECT_EQ(shape((x * x + one + one) * (y + one + one)), (sizes {1, 1, 2, 1}));
    EXPECT_EQ(shape((x * x + one + one) * (x + one)), (sizes {1, 1, 2, 1}));
  }
  {
    // Over GF(2) no point serves in x (x² + (y² + y)x + y² + y + 1 is (x + 1)² at y = 0 and y = 1), nor in y, where
    // the product is not separable (x + 1 divides it and its derivative): Kronecker's substitution, its factors
    // recombined.
    const auto [x, y, z, one] {three(2)};
    EXPECT_EQ(shape((x + y * y + y + one) * (x + one)), (sizes {1, 1, 2, 1}));
    // x² + (y² + y)x + 1: none in x either, but one in y (at x = 1, y² + y): no Kronecker substitution.
    const Z only_y {x * x + (y * y + y) * x + one};
    EXPECT(mf::field_point(only_y, 0, 0, nullptr).factors.empty() && !mf::field_point(only_y, 1, 0, nullptr).factors.empty());
    EXPECT_EQ(shape(only_y), (sizes {3, 1}));
    // The audit's x² + x·y^N + x·y + 1, N = 160: Kronecker's substitution would factor degree 483; in y, each of the
    // two points taken once (2.2 s before, drawing 64 points per round over 16 rounds).
    const Z wide {(x * x) + (x * pow(y, 160)) + (x * y) + one};
    EXPECT_EQ(shape(wide).size(), std::size_t {2});
  }
  {
    // A point forced: x² − y at y = 2 over GF(7) splits as (x − 3)(x + 3), so that Wang's lifting fails, and the
    // recombination finds nothing; with x + y beside it, it finds x + y.
    const auto [x, y, z, one] {three(7)};
    const integer m {7};
    const auto    at = [&m](long a) {
                         return std::vector<zmod> {zmod {integer {}, m}, zmod {integer {a}, m}, zmod {integer {}, m}};
                       };
    const auto    linear = [&m](long a) {
                             return polynomial<zmod> {{zmod {integer {a}, m}, zmod {integer {1}, m}}, m};
                           };
    std::vector<Z> out;
    mf::field_factor_at(x * x - y, 0, {.point = at(2), .factors = {linear(-3), linear(3)}}, out, nullptr);
    EXPECT_EQ(out.size(), std::size_t {1});
    out.clear();
    mf::field_factor_at(algebraical::detail::gcd_normal((x * x - y) * (x + y)), 0,
                        {.point = at(2), .factors = {linear(-3), linear(3), linear(2)}}, out, nullptr);
    EXPECT_EQ(out.size(), std::size_t {2});
  }
  {
    // x² − y − 1 over GF(7) splits at the origin, x² − 1, and not at a point where y + 1 is no square: that point is
    // kept.
    const auto [x, y, z, one] {three(7)};
    EXPECT_EQ(mf::field_point(x * x - y - one, 0, 0, nullptr).factors.size(), std::size_t {1});
  }
  {
    // x² − (y³ − y + 1) over GF(3), irreducible, splits as x² − 1 at every point (y³ = y there): the lifting in x
    // fails at every round of points, and in y succeeds, its image irreducible at x = 0.
    const auto [x, y, z, one] {three(3)};
    EXPECT(shape((x * x) - pow(y, 3) + y - one) == (std::vector<std::size_t> {3, 1}));
    // In y from no point (the audit's A-37: no round when the points are few, so nothing was tried).
    EXPECT(mf::field_lift((x * x) - pow(y, 3) + y - one, 1, {.point = {}, .factors = {}}, nullptr).lifted.has_value());
    // Beside x + y: in y, both factors.
    EXPECT(shape(((x * x) - pow(y, 3) + y - one) * (x + y)) == (std::vector<std::size_t> {1, 1, 3, 1}));
  }
  {
    // x³y³ + x³ + y³ + 2 over GF(5), irreducible, a pure cubic in x and in y, each residue a cube: its images split at
    // every point in both, the lifting fails in both (and z is not in it), and the power series and the
    // recombination find it irreducible; beside x + y + 1, both factors.
    const auto [x, y, z, one] {three(5)};
    const Z    cubic {(pow(x, 3) * pow(y, 3)) + pow(x, 3) + pow(y, 3) + one + one};
    EXPECT(shape(cubic) == (std::vector<std::size_t> {6, 1}));
    EXPECT(shape(cubic * (x + y + one)) == (std::vector<std::size_t> {1, 1, 6, 1}));
  }
  {
    // The same over GF(11), in three variables: 121 points, more than the 64 drawn, so random ones, and the rounds.
    const auto [x, y, z, one] {three(11)};
    const Z    cubic {(pow(x, 3) * pow(y, 3)) + pow(x, 3) + pow(y, 3) + one + one};
    EXPECT(!mf::point_space(cubic).has_value());
    EXPECT(shape(cubic) == (std::vector<std::size_t> {6, 1}));
    EXPECT(shape(cubic * (x + y + one)) == (std::vector<std::size_t> {1, 1, 6, 1}));
    EXPECT(shape(((x * x) - y) * (x + z)) == (std::vector<std::size_t> {1, 1, 2, 1}));
    // x² − y − z − 1, irreducible, splits at the three points of round 0, not at those of round 1: lifted there.
    const Z                    split  {(x * x) - y - z - one};
    const mf::field_evaluation first  {mf::field_point(split, 0, 0, nullptr)};
    const mf::field_lifting    lifted {mf::field_lift(split, 0, first, nullptr)};
    EXPECT(first.factors.size() == 2 && lifted.best.factors.size() == 1 && lifted.lifted.has_value());
  }
  {
    // Few points (A-37), each taken: x² − y over GF(23) splits at y = 1, 2, 3, 4, the first three that serve, and not
    // at 5. x^30 − 1 − y^31 + y over GF(31), irreducible: x^30 − 1 at every y, 30 factors, and the lifting in x
    // fails; in y, y^31 − y + 1 (irreducible, Artin and Schreier's) at x = 0 (the recombination of 30 factors before).
    const integer              m      {23};
    const zmod                 unit   {integer {1}, m};
    const Z                    square {Z::from_terms(2, {{.exponents = {2, 0}, .coefficient = unit}, {.exponents = {0, 1}, .coefficient = -unit}}, m)};
    const mf::field_evaluation at     {mf::field_point(square, 0, 0, nullptr)};
    EXPECT(at.factors.size() == 1 && (at.point.at(1) == zmod {integer {5}, m}));
    const integer q                   {31};
    const zmod    one                 {integer {1}, q};
    const Z       artin               {Z::from_terms(2, {{.exponents = {30, 0}, .coefficient = one}, {.exponents = {0, 0}, .coefficient = -one},
                                                       {.exponents = {0, 31}, .coefficient = -one}, {.exponents = {0, 1}, .coefficient = one}},
                                                     q)};
    EXPECT(shape(artin) == (std::vector<std::size_t> {31, 1}));
  }
  {
    // The Kronecker substitution's degree overflows a word; passes the bound, 2^20 (1024 · 1025).
    const integer m    {2};
    const Z       huge {Z::from_terms(2, {{.exponents = {std::uint64_t {1} << 33U, 0}, .coefficient = zmod {integer {1}, m}},
                                        {.exponents = {0, std::uint64_t {1} << 33U}, .coefficient = zmod {integer {1}, m}}},
                                      m)};
    EXPECT(!mf::kronecker_weights(huge).has_value());
    std::vector<Z> out;
    EXPECT_THROWS(mf::field_kronecker(huge, out, nullptr), std::length_error);
    const Z        past {Z::from_terms(2, {{.exponents = {1023, 0}, .coefficient = zmod {integer {1}, m}},
                                         {.exponents = {0, 1024}, .coefficient = zmod {integer {1}, m}}},
                                       m)};
    EXPECT(!mf::kronecker_weights(past).has_value());
  }
  {
    // Kronecker's substitution makes t a factor 13 times over: each power of it is tried once, not once per subset.
    const auto [a, b, c, one] {three(2)};
    const std::vector<Z>                  want {a, a * b * c + a + one, a * c * c + b * b, a * b * c * c + a * b + c};
    const mpolynomial_factorization<zmod> got  {factor(want[0] * want[1] * want[2] * want[3])};
    EXPECT_EQ(got.factors.size(), want.size());
    for (const Z& g : want) {
      EXPECT(std::ranges::any_of(got.factors, [&](const algebraical::mpolynomial_factor<zmod>& h) { return h.factor == g && h.multiplicity == 1; }));
    }
    // The ways to take 3 from groups of 3, 1 and 2 equal factors, each once.
    const sizes              limits {3, 1, 2};
    sizes                    counts {mf::first_counts(limits, 3)};
    std::vector<sizes>       seen   {counts};
    while (mf::next_counts(counts, limits)) {
      seen.push_back(counts);
    }
    EXPECT(seen == (std::vector<sizes> {{3, 0, 0}, {2, 1, 0}, {2, 0, 1}, {1, 1, 1}, {1, 0, 2}, {0, 1, 2}}));
    EXPECT(counts == (sizes {0, 1, 2}));
  }
  {
    // A composite modulus, zero, the stop flag.
    const auto [x, y, z, one] {three(6)};
    EXPECT_THROWS(static_cast<void>(factor(x + y)), std::domain_error);
    const auto [a, b, c, unit] {three(7)};
    const mpolynomial_factorization<zmod> zero {factor(a * unit.zero())};
    EXPECT(zero.unit.is_zero() && zero.factors.empty());
    EXPECT(factor((unit + unit + unit) * (a + b)).unit == zmod(integer {3}, integer {7}));
    std::atomic<bool> stop {true};
    EXPECT_THROWS(static_cast<void>(factor((a * b + c) * (a + b * c), &stop)), algebraical::stopped);
  }
}

TEST(poly_multivariate_factor_wide_degrees)
{
  using algebraical::zmod;
  const std::uint64_t wide  {std::uint64_t {1} << 32U};
  const integer       seven {7};
  // x^(2^32), alone and times y, over Z, Q and GF(7): x with multiplicity 2^32, which a 32-bit size_t cannot hold,
  // so that there it is refused, never wrapped to 0.
  const auto power = []<class R>(const typename mpolynomial<R>::context_type& context, std::uint64_t e) {
                       bool right {true};
                       for (const std::size_t variables : {std::size_t {1}, std::size_t {2}}) {
                         std::vector<std::uint64_t> exponents(variables, 1);
                         exponents[0] = e;
                         const mpolynomial<R> p {
                           mpolynomial<R>::from_integers(variables, {{.exponents = exponents, .coefficient = integer {1}}}, context)};
                         if constexpr (sizeof(std::size_t) < sizeof(std::uint64_t)) {
                           try {
                             static_cast<void>(factor(p));
                             right = false;
                           }
                           catch (const std::length_error&) {}
                         }
                         else {
                           const mpolynomial_factorization<R> f {factor(p)};
                           right = right && f.factors.size() == variables && f.factors[0].multiplicity == e
                                   && f.factors[0].factor == mpolynomial<R>::variable(0, variables, context);
                         }
                       }
                       return right;
                     };
  EXPECT(power.operator()<integer>({}, wide));
  EXPECT(power.operator()<rational>({}, wide));
  EXPECT(power.operator()<zmod>(seven, wide));
  // x^(n + 1) − 1, of which a cut degree kept x − 1 alone (the product of the factors no longer the polynomial), and
  // x^(n + 2) + x^5000 − 2, whose dense form a cut degree had no room for: refused where the dense form cannot be made
  // (everywhere past the largest vector, on a 32-bit build from 2^32 on).
  const auto refused = []<class R>(const typename mpolynomial<R>::context_type& context, std::uint64_t n) {
                         const auto refuses = [](const mpolynomial<R>& p) {
                                                try {
                                                  static_cast<void>(factor(p));
                                                  return false;
                                                }
                                                catch (const std::length_error&) {
                                                  return true;
                                                }
                                              };
                         const mpolynomial<R> less {mpolynomial<R>::from_integers(
                                                      1, {{.exponents = {n + 1}, .coefficient = integer {1}}, {.exponents = {0}, .coefficient = integer {-1}}},
                                                      context)};
                         const mpolynomial<R> more {mpolynomial<R>::from_integers(1, {{.exponents = {n + 2}, .coefficient = integer {1}},
                                                                                    {.exponents = {5000}, .coefficient = integer {1}},
                                                                                    {.exponents = {0}, .coefficient = integer {-2}}}, context)};
                         return refuses(less) && refuses(more);
                       };
  const auto every_ring = [&](std::uint64_t n) {
                            return refused.operator()<integer>({}, n) && refused.operator()<rational>({}, n) && refused.operator()<zmod>(seven, n);
                          };
  EXPECT(every_ring(std::uint64_t {1} << 62U));
  if constexpr (sizeof(std::size_t) < sizeof(std::uint64_t)) {
    EXPECT(every_ring(wide));
  }
}
