// The factorisation of multivariate polynomials over the integers and the rationals: known factorisations (the
// content and its sign, the variables that divide, the content in the main variable, the square-free parts, the
// univariate parts, irreducible polynomials), every product checked against the polynomial; the main variable's
// choice; the lifting's paths forced through a point (an image that splits further, so that Wang's lifting fails and
// the series' recombination finds the factors) and through a prime too small (whose factors do not multiply back);
// the stop flag.
#include <atomic>
#include <cstddef>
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
  // x² − y at y = 4 splits as (x − 2)(x + 2): Wang's lifting finds no factors, nor does the recombination.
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
