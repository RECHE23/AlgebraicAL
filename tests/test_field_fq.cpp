// The finite fields chosen at run time, fq over fq_field: every operation on every pair of elements of GF(49), and
// on random pairs of GF(256) and GF((2^61 − 1)^2), against gfq<P, K> of the same (least) modulus; inverses, powers
// (negative too), the Frobenius map, the trace and the norm; a modulus given explicitly, degree 1, the default field;
// text; polynomials over such a field; the errors.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/integer/functions.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::fq;
  using algebraical::fq_field;
  using algebraical::gfq;
  using algebraical::integer;

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};

  // An element of gfq<P, K> as one of fq_field(P, K).
  template <std::uint64_t P, std::size_t K>
  fq image(const gfq<P, K>& x,
           const fq_field&  field)
  {
    std::vector<integer> c;
    for (const std::uint64_t d : x.coefficients()) {
      c.emplace_back(d);
    }
    return fq::from_coefficients(c, field);
  }

  // The element of gfq<P, K> of the given number, its digits in base P the coefficients.
  template <std::uint64_t P, std::size_t K>
  gfq<P, K> numbered(std::uint64_t n)
  {
    std::vector<integer> digits;
    for (std::size_t i {0}; i < K; ++i) {
      digits.emplace_back(n % P);
      n /= P;
    }
    return gfq<P, K>::from_coefficients(digits);
  }

  // Every operation of x and y, against gfq's.
  template <std::uint64_t P, std::size_t K>
  bool agree(const gfq<P, K>& x,
             const gfq<P, K>& y,
             const fq_field&  field)
  {
    const fq a  {image(x, field)};
    const fq b  {image(y, field)};
    bool     ok {a + b == image(x + y, field) && a - b == image(x - y, field) && a * b == image(x * y, field) &&
                 -a == image(-x, field) && a.is_zero() == x.is_zero() && a.to_string() == x.to_string() &&
                 frobenius(a) == image(frobenius(x), field) && trace(a).value() == trace(x).value() &&
                 norm(a).value() == norm(x).value()};
    if (!y.is_zero()) {
      ok = ok && a / b == image(x / y, field) && inverse(b) == image(inverse(y), field) &&
           pow(b, integer {-5}) == image(pow(y, integer {-5}), field);
    }
    return ok;
  }
} // namespace

TEST(field_fq_against_gfq)
{
  const fq_field f49 {integer {7}, 2};
  bool           all {true};
  for (std::uint64_t i {0}; i < 49; ++i) {
    for (std::uint64_t j {0}; j < 49; ++j) {
      all = all && agree(numbered<7, 2>(i), numbered<7, 2>(j), f49);
    }
  }
  EXPECT(all);
  const fq_field                f256   {integer {2}, 8};
  const fq_field                fbig   {integer {m61}, 2};
  algebraical::splitmix64       random {20261226};
  const auto                    big    = [&random] {
                                           const std::vector<integer> c {integer {random.below(m61)}, integer {random.below(m61)}};
                                           return gfq<m61, 2>::from_coefficients(c);
                                         };
  for (int k {0}; k < 200; ++k) {
    EXPECT(agree(numbered<2, 8>(random.below(256)), numbered<2, 8>(random.below(256)), f256));
    EXPECT(agree(big(), big(), fbig));
  }
  // The same least moduli: AES's x^8 + x^4 + x^3 + x + 1 over GF(2).
  EXPECT(std::vector<algebraical::limb>(f256.modulus().begin(), f256.modulus().end()) ==
         (std::vector<algebraical::limb> {1, 1, 0, 1, 1, 0, 0, 0}));
  EXPECT_EQ(f256.order(), integer {256});
  EXPECT_EQ(f256.characteristic(), integer {2});
  EXPECT_EQ(f256.degree(), std::size_t {8});
}

TEST(field_fq_fields_text_and_errors)
{
  // x^2 + x + 2 over GF(3), given: a^2 = −a − 2 = 2a + 1.
  const std::vector<integer> given {integer {2}, integer {1}};
  const fq_field             f9    {integer {3}, given};
  const fq                   a     {fq::generator(f9)};
  EXPECT_EQ((a * a).to_string(), std::string {"2*a + 1"});
  EXPECT_EQ(pow(a, integer {8}), fq(integer {1}, f9));
  EXPECT_EQ(pow(a, integer {}), fq(integer {1}, f9));
  EXPECT(f9 != fq_field(integer {3}, 2)); // the least modulus of degree 2 over GF(3) is x^2 + 1
  EXPECT(fq_field(integer {5}, 2) != fq_field(integer {3}, 2));
  EXPECT(fq(integer {1}, fq_field(integer {5}, 1)) != fq(integer {1}, fq_field(integer {3}, 1)));
  // Degree 1: GF(5) given as x − 3, its generator 3.
  const std::vector<integer> linear {integer {-3}};
  const fq_field             f5     {integer {5}, linear};
  EXPECT_EQ(fq::generator(f5), fq(integer {3}, f5));
  EXPECT_EQ(fq(integer {-1}, f5).to_string(16), std::string {"4"});
  // The default: zero in GF(2).
  const fq zero {};
  EXPECT(zero.is_zero() && zero.field() == fq_field {} && zero.field().order() == integer {2});
  EXPECT_EQ(zero.to_string(), std::string {"0"});
  EXPECT_EQ(+a, a);
  // The ring traits.
  using traits = algebraical::ring_traits<fq>;
  static_assert(traits::is_field && algebraical::field<fq> && !algebraical::residue_ring<fq>);
  EXPECT_EQ(traits::from_integer(integer {7}, traits::context(a)), fq(integer {1}, f9));
  // Errors.
  EXPECT_THROWS(fq_field(integer {6}, 2), std::domain_error);
  EXPECT_THROWS(fq_field(integer {1}, 2), std::domain_error);
  EXPECT_THROWS(fq_field(integer {1} << 64, 2), std::domain_error);
  EXPECT_THROWS(fq_field(integer {3}, 0), std::invalid_argument);
  EXPECT_THROWS(fq_field(integer {3}, std::vector<integer> {}), std::invalid_argument);
  EXPECT_THROWS(fq_field(integer {3}, std::vector<integer> {integer {2}, integer {0}}), std::domain_error); // x² − 1
  const fq b {fq::generator(fq_field {integer {3}, 2})};
  EXPECT_THROWS(static_cast<void>(a + b), std::domain_error);
  EXPECT_THROWS(static_cast<void>(a - b), std::domain_error);
  EXPECT_THROWS(static_cast<void>(a * b), std::domain_error);
  EXPECT_THROWS(static_cast<void>(a / fq(integer {}, f9)), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(fq::from_coefficients(std::vector<integer>(3, integer {1}), f9)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(a.to_string(1)), std::invalid_argument);
  // Compile time.
  static_assert([] {
                  const fq_field f {integer {3}, 2};
                  const fq       g {fq::generator(f)};
                  return inverse(g) * g == fq(integer {1}, f) && pow(g, integer {8}) == fq(integer {1}, f);
                }());
}

TEST(field_fq_polynomials)
{
  using algebraical::polynomial;
  // x^2 + 1 = (x − a)(x + a) over GF(9) of modulus x^2 + 1.
  const fq_field         f9        {integer {3}, 2};
  const fq               a         {fq::generator(f9)};
  const fq               one       {integer {1}, f9};
  const fq               zero      {integer {}, f9};
  const polynomial<fq>   p         {std::vector<fq> {one, zero, one}, f9};
  const polynomial<fq>   x_minus_a {std::vector<fq> {-a, one}, f9};
  EXPECT(div_rem(p, x_minus_a).remainder.is_zero());
  EXPECT_EQ(gcd(p, x_minus_a), x_minus_a);
  EXPECT_EQ((polynomial<fq> {std::vector<fq> {one, a + one}, f9}).to_string(), std::string {"(a + 1)*x + 1"});
  // In several variables too: a coefficient that is a sum in parentheses, before its monomial, not alone.
  using algebraical::mpolynomial;
  const mpolynomial<fq> x0 {mpolynomial<fq>::variable(0, 2, f9)};
  const mpolynomial<fq> c  {mpolynomial<fq>::constant(a + one, 2)};
  EXPECT_EQ(((c * x0) + c).to_string(), std::string {"(a + 1)*x1 + a + 1"});
}

TEST(field_fq_moved_from)
{
  // A field and an element moved from are GF(2) and its zero, nothing allocated, and usable as any other: nothing
  // writes past their empty storage (the default constructors once did, after a move).
  using algebraical::zmod;
  const fq_field gf49 {integer {7}, 2};
  const fq       a    {fq::generator(gf49)};
  const fq_field gf2  {};
  const fq       one  {integer {1}, gf2};
  static_assert(std::is_nothrow_move_constructible_v<fq_field> && std::is_nothrow_move_assignable_v<fq_field>);
  static_assert(std::is_nothrow_move_constructible_v<fq> && std::is_nothrow_move_assignable_v<fq>);
  // NOLINTBEGIN(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
  fq_field       f {gf49};
  const fq_field g {std::move(f)};
  EXPECT(g == gf49);
  EXPECT(f == gf2 && f.degree() == 1 && f.characteristic() == integer {2} && f.order() == integer {2});
  EXPECT(fq(integer {3}, f) == one && fq::generator(f) == fq::generator(gf2));
  fq_field h {integer {5}, 3};
  h = std::move(f);
  EXPECT(h == gf2);
  fq_field& field_alias {h};
  h = std::move(field_alias); // NOLINT(clang-diagnostic-self-move)
  EXPECT(h == gf2);
  fq_field k {integer {3}, 2};
  k = gf49;
  EXPECT(k == gf49);
  fq       b {a};
  const fq c {std::move(b)};
  EXPECT(c == a);
  EXPECT(b == fq {} && b.is_zero() && b.to_string() == "0" && b.coefficients().size() == 1);
  EXPECT(-b == fq {} && b + one == one && b - one == one && (b * one).is_zero() && pow(b, integer {0}) == one);
  EXPECT(frobenius(b).is_zero() && trace(b) == zmod(0, 2) && norm(b) == zmod(0, 2) && inverse(one + b) == one);
  EXPECT_THROWS(static_cast<void>(inverse(b)), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(b + a), std::domain_error);
  fq d {std::move(b)};
  d += one;
  EXPECT(d == one);
  fq e {std::move(d)};
  d -= one;
  EXPECT(d == one);
  fq m {std::move(e)};
  e *= one;
  EXPECT(e.is_zero() && m == one);
  fq n {a};
  fq o {a};
  n = std::move(o);
  EXPECT(n == a && o == fq {});
  fq& element_alias {n};
  n = std::move(element_alias); // NOLINT(clang-diagnostic-self-move)
  EXPECT(n == a);
  fq q {a};
  q = c;
  EXPECT(q == a);
  // NOLINTEND(bugprone-use-after-move, hicpp-invalid-access-moved, clang-analyzer-cplusplus.Move)
}
