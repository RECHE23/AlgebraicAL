// Polynomials over gf<P> against the same polynomials over zmod modulo P (P = 2^61 − 1): products (the schoolbook's
// and Kronecker's, past its word threshold), division, GCDs, text, the square-free decomposition, the factorisation,
// the irreducibility test and the roots.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::gf;
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::zmod;

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};
  using F     = gf<m61>;
  using fpoly = polynomial<F>;
  using zpoly = polynomial<zmod>;

  // A random polynomial of a degree, its coefficients below m61 (some small, so factors repeat).
  std::vector<integer> draw(algebraical::splitmix64& rng,
                            std::size_t              degree,
                            std::uint64_t            bound)
  {
    std::vector<integer> out;
    for (std::size_t i {0}; i <= degree; ++i) {
      out.emplace_back(rng.below(bound));
    }
    out.back() = integer {1 + rng.below(bound - 1)};
    return out;
  }

  // The same polynomial over both rings.
  bool same(const fpoly& f,
            const zpoly& z)
  {
    return f.to_string() == z.to_string();
  }
} // namespace

TEST(poly_prime_field_arithmetic)
{
  algebraical::splitmix64 rng {11};
  const integer           p   {m61};
  for (std::size_t n : {0U, 1U, 5U, 40U, 111U, 112U, 150U}) {
    const std::vector<integer> a {draw(rng, n, m61)};
    const std::vector<integer> b {draw(rng, n + 3, m61)};
    const fpoly                f {fpoly::from_integers(a, {})};
    const fpoly                g {fpoly::from_integers(b, {})};
    const zpoly                u {zpoly::from_integers(a, p)};
    const zpoly                v {zpoly::from_integers(b, p)};
    EXPECT(same(f * g, u * v));
    EXPECT(same(f + g, u + v) && same(f - g, u - v));
    const auto fd {div_rem(g, f)};
    const auto zd {div_rem(v, u)};
    EXPECT(same(fd.quotient, zd.quotient) && same(fd.remainder, zd.remainder));
    EXPECT(same(gcd(f * g, f), gcd(u * v, u)));
  }
  EXPECT((fpoly {} *fpoly {1, 2}).is_zero());
  EXPECT_EQ((fpoly {3, 0, 1}).to_string(), std::string {"x^2 + 3 (mod 2305843009213693951)"});
  EXPECT_EQ(fpoly {}.to_string(), std::string {"0 (mod 2305843009213693951)"});
  EXPECT_EQ(fpoly::monomial(F {5}, 3), (fpoly {0, 0, 0, 5}));
  static_assert((fpoly {-1, 1} *fpoly {1, 1}) == fpoly {-1, 0, 1});
}

TEST(poly_prime_field_factor)
{
  algebraical::splitmix64 rng {12};
  const integer           p   {m61};
  for (int round {0}; round < 30; ++round) {
    // Products of small random factors, some repeated.
    std::vector<integer> a {draw(rng, static_cast<std::size_t>(1 + rng.below(4)), 50)};
    fpoly                f {fpoly::from_integers(a, {})};
    zpoly                u {zpoly::from_integers(a, p)};
    for (std::uint64_t k {rng.below(4)}; k > 0; --k) {
      const std::vector<integer> b {draw(rng, static_cast<std::size_t>(1 + rng.below(3)), 50)};
      f *= fpoly::from_integers(b, {});
      u *= zpoly::from_integers(b, p);
    }
    f *= f;
    u *= u;
    const auto fs {factor(f)};
    const auto zs {factor(u)};
    EXPECT(fs.unit.value() == zs.unit.value() && fs.factors.size() == zs.factors.size());
    for (std::size_t i {0}; i < fs.factors.size(); ++i) {
      EXPECT(same(fs.factors[i].factor, zs.factors[i].factor));
      EXPECT_EQ(fs.factors[i].multiplicity, zs.factors[i].multiplicity);
    }
    const auto fq {square_free_decomposition(f)};
    const auto zq {square_free_decomposition(u)};
    EXPECT(fq.factors.size() == zq.factors.size() && same(fq.factors.front().factor, zq.factors.front().factor));
    EXPECT_EQ(is_irreducible(f), is_irreducible(u));
    EXPECT_EQ(is_irreducible(fs.factors.front().factor), true);
    const auto fr {roots(f)};
    const auto zr {roots(u)};
    EXPECT_EQ(fr.size(), zr.size());
    for (std::size_t i {0}; i < fr.size(); ++i) {
      EXPECT(fr[i].value.value() == zr[i].value.value() && fr[i].multiplicity == zr[i].multiplicity);
    }
  }
  EXPECT(factor(fpoly {}).factors.empty());
  EXPECT_THROWS(static_cast<void>(roots(fpoly {})), std::domain_error);
}
