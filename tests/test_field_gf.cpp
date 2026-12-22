// The prime fields gf<P>: the ring operators, division, inverses and powers against integer arithmetic for every pair
// of elements of GF(2), GF(3) and GF(7); against zmod on random values modulo 2^61 − 1 and 2^64 − 59, the largest
// prime below 2^64; construction from built-in integers (their extremes), integers and rationals; text; square
// roots, orders, primitive roots and logarithms against zmod; the ring traits; the errors: division by zero, a zero
// powered by a negative exponent, a rational whose denominator P divides.
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/integer/functions.hpp>
#include <algebraical/ntheory/primes.hpp>
#include <algebraical/rational/value.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::gf;
  using algebraical::integer;
  using algebraical::rational;
  using algebraical::zmod;

  // x mod n, in [0, n).
  integer mod(const integer& x,
              const integer& n)
  {
    return algebraical::div_rem(x, n, algebraical::rounding::floor).remainder;
  }

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};
  constexpr std::uint64_t p64 {std::numeric_limits<std::uint64_t>::max() - 58}; // 2^64 − 59

  // Every pair of elements of GF(P) against integer arithmetic modulo P.
  template <std::uint64_t P>
  void exhaustive()
  {
    using F = gf<P>;
    const integer p {P};
    for (std::uint64_t a {0}; a < P; ++a) {
      const F x {a};
      EXPECT_EQ(x.word(), a);
      EXPECT_EQ(-x, F {mod(-integer {a}, p)});
      for (std::uint64_t b {0}; b < P; ++b) {
        const F y {b};
        EXPECT_EQ(x + y, F {(a + b) % P});
        EXPECT_EQ(x - y, F {mod(integer {a} - integer {b}, p)});
        EXPECT_EQ(x * y, F {(a * b) % P});
        if (b != 0) {
          EXPECT_EQ((x / y) * y, x);
        }
      }
      for (std::int64_t e {-3}; e < 9; ++e) {
        if (a == 0 && e < 0) {
          EXPECT_THROWS(static_cast<void>(pow(x, integer {e})), std::domain_error);
        }
        else {
          F       expected {1};
          const F base     {e < 0 ? inverse(x) : x};
          for (std::int64_t k {0}; k < (e < 0 ? -e : e); ++k) {
            expected *= base;
          }
          EXPECT_EQ(pow(x, integer {e}), expected);
        }
      }
    }
  }

  // Random elements of GF(P) against zmod modulo P, and the functions of the field.
  template <std::uint64_t P>
  void against_zmod(std::uint64_t seed)
  {
    using F = gf<P>;
    const integer             p   {P};
    algebraical::splitmix64   rng {seed};
    for (int i {0}; i < 2000; ++i) {
      const integer a {integer {rng.next()} - integer {rng.next()} *integer {rng.next()}};
      const integer b {rng.next()};
      const F       x {a};
      const F       y {b};
      const zmod    u {a, p};
      const zmod    v {b, p};
      EXPECT_EQ(x.value(), u.value());
      EXPECT_EQ((x + y).value(), (u + v).value());
      EXPECT_EQ((x - y).value(), (u - v).value());
      EXPECT_EQ((x * y).value(), (u * v).value());
      EXPECT_EQ((-x).value(), (-u).value());
      if (!y.is_zero()) {
        EXPECT_EQ((x / y).value(), (u / v).value());
      }
      const integer e {integer {rng.next()} *integer {rng.next()}};
      EXPECT_EQ(pow(x, e).value(), pow(u, e).value());
      // Square roots: a square has the smaller root; a non-square none.
      const F                square {x * x};
      const std::optional<F> root   {sqrt(square)};
      EXPECT(root.has_value() && *root * *root == square && root->value() <= p / 2);
    }
    // A non-square: the least quadratic non-residue's class.
    std::uint64_t n {2};
    while (algebraical::ntheory::jacobi(integer {n}, p) != -1) {
      ++n;
    }
    EXPECT(!sqrt(F {n}).has_value());
    // The multiplicative group.
    std::uint64_t g {2};
    while (!is_primitive_root(F {g})) {
      ++g;
    }
    EXPECT_EQ(order(F {g}), p - 1);
    EXPECT_EQ(order(F {1}), 1);
    EXPECT_EQ(log(pow(F {g}, integer {12345}), F {g}), std::optional<integer> {integer {12345} % (p - 1)}); // the least
    EXPECT(!log(F {0}, F {g}).has_value());
    // Exponents that are multiples of P − 1, and of zero.
    EXPECT_EQ(pow(F {g}, p - 1), F {1});
    EXPECT_EQ(pow(F {g}, -(p - 1)), F {1});
    EXPECT_EQ(pow(F {0}, integer {0}), F {1});
    EXPECT_EQ(pow(F {0}, p - 1), F {});
    EXPECT_THROWS(static_cast<void>(pow(F {0}, integer {-1})), std::domain_error);
    EXPECT_THROWS(static_cast<void>(inverse(F {0})), std::domain_error);
    EXPECT_THROWS(static_cast<void>(F {5} / F {}), std::domain_error);
  }
} // namespace

TEST(field_gf_small)
{
  exhaustive<2>();
  exhaustive<3>();
  exhaustive<7>();
  // Square roots in GF(7), every element: 0, 1, 2, 4 are squares.
  for (std::uint64_t a {0}; a < 7; ++a) {
    const std::optional<gf<7>> root {sqrt(gf<7> {a})};
    EXPECT_EQ(root.has_value(), a == 0 || a == 1 || a == 2 || a == 4);
    if (root.has_value()) {
      EXPECT(*root * *root == gf<7> {a} && root->word() <= 3);
    }
  }
}

TEST(field_gf_large)
{
  against_zmod<m61>(1);
  against_zmod<p64>(2);
  against_zmod<7>(3);
}

TEST(field_gf_construction_and_text)
{
  using F = gf<7>;
  EXPECT_EQ(F {}, F {0});
  EXPECT_EQ(F {-1}, F {6});
  EXPECT_EQ(F {-7}, F {0});
  EXPECT_EQ(F {-8}, F {6});
  EXPECT_EQ(F {std::numeric_limits<std::int64_t>::min()}, F {mod(integer {std::numeric_limits<std::int64_t>::min()}, integer {7})});
  EXPECT_EQ(F {std::numeric_limits<std::uint64_t>::max()}, F {std::numeric_limits<std::uint64_t>::max() % 7});
  EXPECT_EQ(F {static_cast<signed char>(-3)}, F {4});
  EXPECT_EQ(F {integer {-14}}, F {0});
  EXPECT_EQ(F {integer {-15}}, F {6});
  EXPECT_EQ(F {integer {0}}, F {0});
  EXPECT_EQ(F {pow(integer {10}, 40)}, F {mod(pow(integer {10}, 40), integer {7})});
  EXPECT_EQ(F {rational(3, 4)}, F {3} / F {4});
  EXPECT_EQ(F {rational(-1, 2)} *F {2}, F {-1});
  EXPECT_THROWS(static_cast<void>(F {rational(1, 14)}), std::domain_error);
  EXPECT_EQ(F {3}.to_string(), std::string {"3 (mod 7)"});
  EXPECT_EQ(gf<m61> {255}.to_string(16), std::string {"ff (mod 1fffffffffffffff)"});
  EXPECT_EQ(F::modulus(), 7);
  EXPECT_EQ(+F {5}, F {5});
  EXPECT(F {}.is_zero() && !F {1}.is_zero());
  EXPECT_EQ(gf<p64> {-1}.word(), p64 - 1);
  EXPECT_EQ(gf<p64> {p64}.word(), std::uint64_t {0});
  // The ring traits: an empty context, a field, the integers' images.
  using traits = algebraical::ring_traits<F>;
  static_assert(std::is_empty_v<traits::context_type> && traits::is_field);
  static_assert(algebraical::field<F> && algebraical::residue_ring<F> && algebraical::residue_ring<zmod>);
  static_assert(!algebraical::residue_ring<integer> && !algebraical::residue_ring<rational>);
  EXPECT_EQ(traits::from_integer(integer {-1}, {}), F {6});
  EXPECT_EQ(traits::modulus(traits::context(F {3})), 7);
  EXPECT_EQ(algebraical::ring_traits<zmod>::modulus(integer {9}), 9);
  // Compile-time arithmetic.
  static_assert(gf<m61> {3} *gf<m61> {5} == gf<m61> {15});
  static_assert(inverse(gf<p64> {2}) * gf<p64> {2} == gf<p64> {1});
  static_assert(pow(gf<7> {3}, integer {6}) == gf<7> {1} && -gf<7> {1} == gf<7> {6});
  static_assert(sqrt(gf<7> {2}).value_or(gf<7> {}) == gf<7> {3});
}
