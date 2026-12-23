// The finite fields gfq<P, K>: the field axioms on every pair of elements of GF(4), GF(9) and GF(49) (every triple
// of GF(9)); Fermat's x^q = x and a generator of the multiplicative group; inverses and powers (negative too); the
// Frobenius map, an automorphism; the trace and the norm against the sum and the product of the conjugates (linear
// and multiplicative, the norm as x^((q − 1)/(p − 1))), there and in GF(256) and GF((2^61 − 1)^2); the least
// irreducible moduli (AES's x^8 + x^4 + x^3 + x + 1 over GF(2)) and Rabin's test on reducible polynomials; a modulus
// given explicitly; degree 1; text; polynomials and matrices over these fields; the errors.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/integer/functions.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::gf;
  using algebraical::gfq;
  using algebraical::integer;
  using algebraical::limb;

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};
  using F4   = gfq<2, 2>;
  using F9   = gfq<3, 2>;
  using F49  = gfq<7, 2>;
  using F256 = gfq<2, 8>;
  using Fbig = gfq<m61, 2>;

  // Every element of GF(P^K), from its coefficients.
  template <std::uint64_t P, std::size_t K>
  std::vector<gfq<P, K>> elements()
  {
    std::vector<gfq<P, K>> out;
    std::uint64_t          count {1};
    for (std::size_t i {0}; i < K; ++i) {
      count *= P;
    }
    for (std::uint64_t n {0}; n < count; ++n) {
      std::vector<integer> digits;
      std::uint64_t        rest {n};
      for (std::size_t i {0}; i < K; ++i) {
        digits.emplace_back(rest % P);
        rest /= P;
      }
      out.push_back(gfq<P, K>::from_coefficients(digits));
    }
    return out;
  }

  // The trace and the norm against the conjugates x, x^P, …, x^(P^(K − 1)).
  template <std::uint64_t P, std::size_t K>
  void trace_and_norm(const gfq<P, K>& x)
  {
    using F = gfq<P, K>;
    F sum       {x};
    F product   {x};
    F conjugate {x};
    for (std::size_t i {1}; i < K; ++i) {
      conjugate = frobenius(conjugate);
      sum      += conjugate;
      product  *= conjugate;
    }
    EXPECT_EQ(F {trace(x).value()}, sum);
    EXPECT_EQ(F {norm(x).value()}, product);
    EXPECT_EQ(F {norm(x).value()}, pow(x, (F::order() - 1) / integer {P - 1}));
  }

  // The field axioms over every pair, and the multiplicative group: Fermat, a generator, inverses.
  template <std::uint64_t P, std::size_t K>
  void axioms()
  {
    using F = gfq<P, K>;
    const std::vector<F> all {elements<P, K>()};
    const integer        q   {F::order()};
    EXPECT_EQ(q, integer {all.size()});
    std::size_t generators   {0};
    for (const F& x : all) {
      EXPECT_EQ(pow(x, q), x);
      EXPECT_EQ(x + (-x), F {});
      EXPECT_EQ(+x, x);
      EXPECT_EQ(frobenius(x), pow(x, integer {P}));
      trace_and_norm(x);
      if (!x.is_zero()) {
        EXPECT_EQ(x * inverse(x), F {1});
        EXPECT_EQ(pow(x, integer {-2}), inverse(x * x));
        EXPECT_EQ(pow(x, q - 1), F {1});
        bool generates {true};
        for (std::uint64_t d {2}; d < all.size(); ++d) {
          generates = generates && ((all.size() - 1) % d != 0 || pow(x, integer {(all.size() - 1) / d}) != F {1});
        }
        generators += generates ? 1 : 0;
      }
      for (const F& y : all) {
        EXPECT_EQ(x * y, y * x);
        EXPECT_EQ(frobenius(x + y), frobenius(x) + frobenius(y));
        EXPECT_EQ(frobenius(x * y), frobenius(x) * frobenius(y));
        EXPECT_EQ(trace(x + y), trace(x) + trace(y));
        EXPECT_EQ(norm(x * y), norm(x) * norm(y));
        EXPECT_EQ((x - y) + y, x);
        if (!y.is_zero()) {
          EXPECT_EQ((x / y) * y, x);
        }
      }
    }
    EXPECT(generators > 0);
    EXPECT_THROWS(static_cast<void>(inverse(F {})), std::domain_error);
    EXPECT_THROWS(static_cast<void>(F {1} / F {}), std::domain_error);
    EXPECT_THROWS(static_cast<void>(pow(F {}, integer {-1})), std::domain_error);
    EXPECT_EQ(pow(F {}, integer {0}), F {1});
  }

  // Random elements of a large field: inverses, powers, the trace and the norm.
  template <std::uint64_t P, std::size_t K>
  void random_elements(std::uint64_t seed)
  {
    using F = gfq<P, K>;
    algebraical::splitmix64 rng {seed};
    for (int i {0}; i < 200; ++i) {
      std::vector<integer> c;
      for (std::size_t j {0}; j < K; ++j) {
        c.emplace_back(rng.next());
      }
      const F x {F::from_coefficients(c)};
      if (!x.is_zero()) {
        EXPECT_EQ(x * inverse(x), F {1});
        EXPECT_EQ(pow(x, F::order() - 1), F {1});
      }
      EXPECT_EQ(pow(x, F::order()), x);
      trace_and_norm(x);
    }
  }
} // namespace

TEST(field_extension_axioms)
{
  axioms<2, 2>();
  axioms<3, 2>();
  axioms<7, 2>();
  // Associativity and distributivity over every triple of GF(9).
  const std::vector<F9> all {elements<3, 2>()};
  for (const F9& x : all) {
    for (const F9& y : all) {
      for (const F9& z : all) {
        EXPECT_EQ(x * (y + z), (x * y) + (x * z));
        EXPECT_EQ((x * y) * z, x * (y * z));
      }
    }
  }
}

TEST(field_extension_large)
{
  random_elements<2, 8>(1);
  random_elements<m61, 2>(2);
  // GF(256) with AES's modulus, irreducible but not primitive: a has order 51, and a + 1 (AES's 0x03) generates.
  const F256 a {F256::generator()};
  EXPECT_EQ(pow(a, integer {51}), F256 {1});
  EXPECT(pow(a, integer {17}) != F256 {1} && pow(a, integer {3}) != F256 {1});
  const F256 g {a + F256 {1}};
  EXPECT_EQ(pow(g, integer {255}), F256 {1});
  EXPECT(pow(g, integer {85}) != F256 {1} && pow(g, integer {51}) != F256 {1} && pow(g, integer {15}) != F256 {1});
  EXPECT((F256::modulus() == std::array<std::uint64_t, 8> {1, 1, 0, 1, 1, 0, 0, 0}));
  EXPECT_EQ(pow(a, integer {8}).to_string(), std::string {"a^4 + a^3 + a + 1"});
  EXPECT_EQ(F256::order(), 256);
  EXPECT_EQ(Fbig::characteristic(), integer {m61});
}

TEST(field_extension_moduli_and_text)
{
  using algebraical::detail::ext_is_irreducible;
  using algebraical::detail::least_irreducible;
  using algebraical::detail::word_modulus;
  // The least irreducible polynomials: x over any field in degree 1, x^2 + x + 1 and AES's over GF(2), x^2 + 1 over
  // GF(3) (−1 no square), x^2 + x + 3 over GF(5)... as found, each checked irreducible, and each smaller rejected.
  EXPECT((least_irreducible(5, 1) == std::vector<limb> {0}));
  EXPECT((least_irreducible(2, 2) == std::vector<limb> {1, 1}));
  EXPECT((least_irreducible(3, 2) == std::vector<limb> {1, 0}));
  EXPECT((least_irreducible(2, 8) == std::vector<limb> {1, 1, 0, 1, 1, 0, 0, 0}));
  EXPECT((least_irreducible(2, 3) == std::vector<limb> {1, 1, 0}));
  EXPECT((algebraical::detail::default_modulus<2, 3>() == std::array<std::uint64_t, 3> {1, 1, 0}));
  EXPECT_THROWS(static_cast<void>(least_irreducible(4, 2)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(least_irreducible(1, 2)), std::domain_error);
  // Rabin's test over GF(2): x^2 + x = x (x + 1) passes Fermat's condition and fails the gcd; x^2 + 1 = (x + 1)^2
  // fails Fermat's; x^4 + x + 1 and x^6 + x + 1 are irreducible; x^6 + x^4 + x^3 + x^2 + 1 is
  // (x^2 + x + 1)(x^4 + x^3 + x^2 + x + 1).
  const word_modulus two {2};
  EXPECT(!ext_is_irreducible(std::array<limb, 2> {0, 1}, two));
  EXPECT(!ext_is_irreducible(std::array<limb, 2> {1, 0}, two));
  EXPECT(ext_is_irreducible(std::array<limb, 4> {1, 1, 0, 0}, two));
  EXPECT(ext_is_irreducible(std::array<limb, 6> {1, 1, 0, 0, 0, 0}, two));
  EXPECT(!ext_is_irreducible(std::array<limb, 6> {1, 0, 1, 1, 1, 0}, two));
  EXPECT(ext_is_irreducible(std::array<limb, 5> {1, 0, 1, 0, 0}, two)); // x^5 + x^2 + 1, prime degree 5
  // A large prime: a^(p^2) by composition. x^2 − 1 splits; the least irreducible quadratic is the field's.
  const word_modulus large          {m61};
  EXPECT(!ext_is_irreducible(std::array<limb, 2> {m61 - 1, 0}, large));
  const std::vector<limb> quadratic {least_irreducible(m61, 2)};
  EXPECT(ext_is_irreducible(quadratic, large));
  EXPECT(std::ranges::equal(quadratic, Fbig::modulus()));
  // A modulus given explicitly, and degree 1, where a is the root of x + f(0).
  using G = gfq<2, 4, std::array<std::uint64_t, 4> {1, 0, 0, 1}>; // x^4 + x^3 + 1
  EXPECT_EQ(pow(G::generator(), integer {15}), G {1});
  const G g4 {G::generator() * G::generator() * G::generator() * G::generator()};
  EXPECT_EQ(g4, (G::generator() * G::generator() * G::generator()) + G {1});
  using L = gfq<7, 1>;
  EXPECT_EQ(L::generator(), L {0});
  using M = gfq<7, 1, std::array<std::uint64_t, 1> {3}>; // x + 3: a = −3
  EXPECT_EQ(M::generator(), M {4});
  EXPECT_EQ(trace(M {5}), gf<7> {5});
  EXPECT_EQ(norm(M {5}), gf<7> {5});
  // Construction and text.
  EXPECT_EQ(F9 {-1}, F9 {2});
  EXPECT_EQ(F9 {integer {-4}}, F9 {2});
  const std::array<integer, 2> c {integer {-1}, integer {4}};
  EXPECT_EQ(F9::from_coefficients(c).to_string(), std::string {"a + 2"});
  EXPECT_THROWS(static_cast<void>(F4::from_coefficients(std::vector<integer>(3))), std::invalid_argument);
  EXPECT_EQ(F49 {}.to_string(), std::string {"0"});
  // The base is checked for zero too, on both sides.
  EXPECT_THROWS(static_cast<void>(F49 {}.to_string(99)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(F49 {3}.to_string(1)), std::invalid_argument);
  EXPECT_EQ(F49 {1}.to_string(), std::string {"1"});
  EXPECT_EQ(F49::generator().to_string(), std::string {"a"});
  EXPECT_EQ((F49::generator() * F49 {3} + F49 {5}).to_string(), std::string {"3*a + 5"});
  EXPECT_EQ((F256::generator() * F256::generator() * F256::generator()).to_string(), std::string {"a^3"});
  EXPECT_EQ((pow(F256::generator(), integer {10}) * F256 {1}).to_string(16), std::string {"a^6 + a^5 + a^3 + a^2"});
  const std::array<integer, 3> d {integer {10}, integer {}, integer {11}};
  using G13 = gfq<13, 3>;
  EXPECT_EQ(G13::from_coefficients(d).to_string(16), std::string {"b*a^2 + a"});
  // The ring traits.
  using traits = algebraical::ring_traits<F9>;
  static_assert(std::is_empty_v<traits::context_type> && traits::is_field && algebraical::field<F9>);
  static_assert(!algebraical::residue_ring<F9>);
  EXPECT_EQ(traits::from_integer(integer {5}, traits::context(F9 {})), F9 {2});
  // Characteristic 2: −x = x; in GF(4), a² = a + 1.
  EXPECT_EQ(-F256::generator(), F256::generator());
  EXPECT_EQ(F4::generator() * F4::generator(), F4::generator() + F4 {1});
  // Compile time.
  static_assert(pow(F4::generator(), integer {3}) == F4 {1});
  static_assert(inverse(F9::generator()) * F9::generator() == F9 {1});
}

TEST(field_extension_polynomials_and_matrices)
{
  using algebraical::matrix;
  using algebraical::polynomial;
  const F9 a                     {F9::generator()};
  // x^2 + 1 = (x − a)(x + a) over GF(9), where a^2 = −1.
  const polynomial<F9> p         {F9 {1}, F9 {}, F9 {1}};
  const polynomial<F9> x_minus_a {-a, F9 {1}};
  EXPECT_EQ(div_rem(p, x_minus_a).remainder, polynomial<F9> {});
  EXPECT_EQ(gcd(p, x_minus_a), x_minus_a);
  EXPECT_EQ((polynomial<F9> {F9 {1}, a + F9 {1}}).to_string(), std::string {"(a + 1)*x + 1"});
  EXPECT_EQ((polynomial<F9> {a + F9 {1}, F9 {2}}).to_string(), std::string {"2*x + (a + 1)"});
  // A matrix over GF(256): its inverse and determinant.
  const F256          g {F256::generator()};
  const matrix<F256>  m {{g, F256 {1}}, {F256 {1}, g}};
  EXPECT_EQ(determinant(m), g * g + F256 {1});
  EXPECT(m * inverse(m) == matrix<F256>::identity(2));
  EXPECT_EQ(m.to_string(), std::string {"[[a, 1], [1, a]]"});
}
