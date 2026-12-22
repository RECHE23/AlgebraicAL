// The polynomial type over the integers, the rationals and the residues: construction and trimming, the coefficients,
// evaluation, text, the ring operators; the products by Kronecker's substitution against the schoolbook on random
// polynomials of every size, sign and sparsity, on both sides of the crossovers; the packing's edge cases (a place a
// whole number of limbs wide, negative products, borrows across places); the errors: coefficients of two moduli,
// operands over two rings, a modulus that is not positive.
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;
  using zpoly = polynomial<zmod>;

  static_assert(algebraical::ring<integer> && !algebraical::field<integer>);
  static_assert(algebraical::field<rational> && algebraical::field<zmod>);
  static_assert(!algebraical::ring<double>);

  // The schoolbook product of coefficient lists over the integers, the reference for Kronecker's substitution.
  std::vector<integer> schoolbook(const std::vector<integer>& a,
                                  const std::vector<integer>& b)
  {
    std::vector<integer> out(a.size() + b.size() - 1);
    for (std::size_t i {0}; i < a.size(); ++i) {
      for (std::size_t j {0}; j < b.size(); ++j) {
        out[i + j] += a[i] * b[j];
      }
    }
    return out;
  }

  // A random integer of up to `bits` bits, either sign.
  integer random_integer(algebraical::splitmix64& rng,
                         std::size_t              bits)
  {
    std::vector<std::uint64_t> limbs((bits + 63) / 64);
    for (std::uint64_t& limb : limbs) {
      limb = rng.next();
    }
    integer value {integer::from_limbs(limbs) >> ((limbs.size() * 64) - bits)};
    return (rng.next() & 1U) != 0 ? -value : value;
  }

  // Random coefficients, the last nonzero; sparse ones are zero two times in three.
  std::vector<integer> random_coefficients(algebraical::splitmix64& rng,
                                           std::uint64_t            count,
                                           std::size_t              bits,
                                           bool                     sparse)
  {
    std::vector<integer> out;
    for (std::uint64_t k {0}; k < count; ++k) {
      out.push_back(sparse && rng.below(3) != 0 ? integer {} : random_integer(rng, bits));
    }
    while (out.back().is_zero()) {
      out.back() = random_integer(rng, bits);
    }
    return out;
  }
} // namespace

TEST(poly_polynomial_construction)
{
  const ipoly zero {};
  EXPECT(zero.is_zero());
  EXPECT_EQ(zero.degree(), -1);
  EXPECT_EQ(zero.leading(), 0);
  EXPECT_EQ(zero.coefficient(3), 0);
  EXPECT_EQ(ipoly {std::vector<integer> {}}, zero);
  EXPECT_EQ((ipoly {0, 0, 0}), zero);
  const ipoly p {1, -2, 0, 3, 0, 0};
  EXPECT_EQ(p.degree(), 3);
  EXPECT_EQ(p.coefficients().size(), 4U);
  EXPECT_EQ(p.coefficient(1), -2);
  EXPECT_EQ(p.coefficient(9), 0);
  EXPECT_EQ(p.leading(), 3);
  EXPECT_EQ(p.zero(), 0);
  EXPECT_EQ(p.one(), 1);
  EXPECT_EQ(ipoly::monomial(integer {5}, 3), (ipoly {0, 0, 0, 5}));
  EXPECT(ipoly::monomial(integer {}, 3).is_zero());
  EXPECT_EQ(ipoly::from_integers({1, 2}, {}), (ipoly {1, 2}));
  EXPECT(p.context() == algebraical::no_context {});

  const qpoly q {rational(1, 2), rational {}, rational(-3)};
  EXPECT_EQ(q.degree(), 2);
  EXPECT_EQ(q.coefficient(0), rational(1, 2));
  EXPECT_EQ(q.coefficient(5), 0);
  EXPECT_EQ(q.leading(), -3);
  EXPECT(qpoly {std::vector<rational> {}}.is_zero());
  EXPECT_EQ(qpoly {}.leading(), 0);
  EXPECT_EQ(qpoly::from_integers({3, 0, 0}, {}), (qpoly {rational {3}}));
  EXPECT_EQ((qpoly {1, 0, -2, 0}), (qpoly {rational(1), rational(), rational(-2)}));
  EXPECT_EQ((ipoly {integer {1}, integer {-2}}), (ipoly {1, -2}));
  EXPECT_EQ(qpoly::monomial(rational(2, 3), 1).coefficient(1), rational(2, 3));

  const zpoly z {zpoly::from_integers({8, -1, 14, 0}, integer {7})};
  EXPECT_EQ(z.degree(), 1);
  EXPECT_EQ(z.coefficient(0), zmod(1, 7));
  EXPECT_EQ(z.coefficient(1), zmod(6, 7));
  EXPECT_EQ(z.coefficient(2), zmod(0, 7));
  EXPECT_EQ(z.leading(), zmod(6, 7));
  EXPECT_EQ(z.context(), 7);
  EXPECT_EQ(z.one(), zmod(1, 7));
  EXPECT_EQ((zpoly {zmod(1, 5), zmod(2, 5)}).context(), 5);
  EXPECT_EQ(zpoly {}.context(), 1);
  EXPECT_EQ(zpoly {std::vector<zmod> {}}.context(), 1);
  EXPECT_EQ(zpoly {}.leading(), zmod {});
  EXPECT(zpoly::from_integers({7, 14}, integer {7}).is_zero());
  EXPECT(zpoly::from_integers({}, integer {7}).is_zero());
  EXPECT(zpoly::from_integers({5, 3}, integer {1}).is_zero());
  EXPECT_EQ(zpoly::monomial(zmod(3, 11), 2).context(), 11);
  EXPECT_THROWS((zpoly {zmod(1, 5), zmod(2, 7)}), std::domain_error);
  EXPECT_THROWS((zpoly {std::vector<zmod> {zmod(1, 5)}, integer {7}}), std::domain_error);
  EXPECT_THROWS((zpoly {std::vector<zmod> {}, integer {0}}), std::domain_error);
  EXPECT_THROWS(zpoly::from_integers({1}, integer {-3}), std::domain_error);
}

TEST(poly_polynomial_evaluation_and_text)
{
  const ipoly p {1, -2, 0, 3};
  EXPECT_EQ(p(integer {}), 1);
  EXPECT_EQ(p(integer {2}), 21);
  EXPECT_EQ(p(integer {-3}), -74);
  EXPECT_EQ(ipoly {}(integer {9}), 0);
  EXPECT_EQ(p.to_string(), std::string {"3*x^3 - 2*x + 1"});
  EXPECT_EQ((ipoly {-1, 1}).to_string("t"), std::string {"t - 1"});
  EXPECT_EQ((ipoly {0, -1, 0, -1}).to_string(), std::string {"-x^3 - x"});
  EXPECT_EQ((ipoly {-7}).to_string(), std::string {"-7"});
  EXPECT_EQ(ipoly {}.to_string(), std::string {"0"});

  const qpoly q {rational(1, 2), rational {}, rational(-3, 4)};
  EXPECT_EQ(q(rational(2)), rational(-5, 2));
  EXPECT_EQ(q.to_string(), std::string {"-3/4*x^2 + 1/2"});
  EXPECT_EQ(qpoly {}.to_string(), std::string {"0"});

  const zpoly z {zpoly::from_integers({1, 0, 1, 6}, integer {7})};
  EXPECT_EQ(z(zmod(2, 7)), zmod(4, 7));
  EXPECT_EQ(z.to_string(), std::string {"6*x^3 + x^2 + 1 (mod 7)"});
  EXPECT_EQ(zpoly::from_integers({}, integer {7}).to_string(), std::string {"0 (mod 7)"});
  EXPECT_THROWS(static_cast<void>(z(zmod(2, 5))), std::domain_error);
}

TEST(poly_polynomial_arithmetic)
{
  const ipoly a {1, -2, 0, 3};
  const ipoly b {-1, 2};
  EXPECT_EQ(+a, a);
  EXPECT_EQ(-a, (ipoly {-1, 2, 0, -3}));
  EXPECT_EQ(a + b, (ipoly {0, 0, 0, 3}));
  EXPECT_EQ(b + a, (ipoly {0, 0, 0, 3}));
  EXPECT_EQ(a - a, ipoly {});
  EXPECT_EQ(b - a, (ipoly {-2, 4, 0, -3}));
  EXPECT_EQ(a * b, (ipoly {-1, 4, -4, -3, 6}));
  EXPECT_EQ(a * ipoly {}, ipoly {});
  EXPECT_EQ(ipoly {} *a, ipoly {});
  EXPECT_EQ(a * integer {2}, (ipoly {2, -4, 0, 6}));
  EXPECT_EQ(integer {0} *a, ipoly {});
  ipoly c {a};
  c *= b;
  EXPECT_EQ(c, a * b);

  const qpoly q {rational(1, 2), rational(1, 3)};
  const qpoly r {rational(-1, 2), rational(2)};
  EXPECT_EQ(q + r, (qpoly {rational {}, rational(7, 3)}));
  EXPECT_EQ(q - q, qpoly {});
  EXPECT_EQ(-q, (qpoly {rational(-1, 2), rational(-1, 3)}));
  EXPECT_EQ(+q, q);
  EXPECT_EQ(r - q, (qpoly {rational(-1), rational(5, 3)}));
  EXPECT_EQ(q * r, (qpoly {rational(-1, 4), rational(5, 6), rational(2, 3)}));
  EXPECT_EQ(q * qpoly {}, qpoly {});
  EXPECT_EQ(rational(6) * q, (qpoly {rational(3), rational(2)}));
  EXPECT_EQ(q * rational(0), qpoly {});

  const integer n {6};
  const zpoly   x {zpoly::from_integers({1, 2}, n)};
  const zpoly   y {zpoly::from_integers({5, 3}, n)};
  EXPECT_EQ(x + y, zpoly::from_integers({0, 5}, n));
  EXPECT_EQ(x - y, zpoly::from_integers({2, 5}, n));
  EXPECT_EQ(y - x, zpoly::from_integers({4, 1}, n));
  EXPECT_EQ(-x, zpoly::from_integers({5, 4}, n));
  EXPECT_EQ(+x, x);
  EXPECT_EQ(x * y, zpoly::from_integers({5, 1}, n)); // 6x² vanishes modulo 6
  EXPECT_EQ(x * zmod(3, 6), zpoly::from_integers({3}, n));
  EXPECT_EQ(zmod(2, 6) * y, zpoly::from_integers({4}, n));
  EXPECT_EQ(x * zpoly::from_integers({}, n), zpoly::from_integers({}, n));
  const zpoly other {zpoly::from_integers({1}, integer {7})};
  EXPECT_THROWS(static_cast<void>(x + other), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x - other), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x * other), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x * zmod(1, 7)), std::domain_error);
  EXPECT(!(x == zpoly::from_integers({1, 2}, integer {7})));
}

TEST(poly_polynomial_kronecker)
{
  algebraical::splitmix64 rng {20261221};
  // Lengths and coefficient sizes on both sides of the crossover (4 plus the limb count over the integers).
  for (const std::size_t bits : {1U, 7U, 63U, 64U, 65U, 300U, 1100U}) {
    for (const std::size_t length : {1U, 3U, 5U, 9U, 24U, 70U}) {
      for (int round {0}; round < 3; ++round) {
        const std::vector<integer> a        {random_coefficients(rng, length, bits, round == 1)};
        const std::vector<integer> b        {random_coefficients(rng, length + rng.below(9), bits, round == 2)};
        const std::vector<integer> expected {schoolbook(a, b)};
        EXPECT_EQ((ipoly {a} *ipoly {b}).coefficients(), expected);
        EXPECT_EQ(algebraical::detail::kronecker_multiply(a, b), expected);
        // A small odd modulus or a power of two, by turns.
        integer modulus {integer {1} << bits};
        if (round == 1) {
          modulus = 97;
        }
        std::vector<integer> reduced;
        reduced.reserve(expected.size());
        for (const integer& c : expected) {
          reduced.push_back(div_rem(c, modulus, algebraical::rounding::euclidean).remainder);
        }
        const zpoly product {zpoly::from_integers(a, modulus) * zpoly::from_integers(b, modulus)};
        EXPECT_EQ(product, zpoly::from_integers(reduced, modulus));
      }
    }
  }
  // A place of exactly one limb (31 + 31 + bit_width(1) + 1 = 64 bits), negative products, borrows between places.
  const std::vector<integer> big   {(integer {1} << 31) - 1};
  EXPECT_EQ(algebraical::detail::kronecker_multiply(big, big), schoolbook(big, big));
  const std::vector<integer> minus {-((integer {1} << 31) - 1)};
  EXPECT_EQ(algebraical::detail::kronecker_multiply(big, minus), schoolbook(big, minus));
  const std::vector<integer> mixed {integer {-5}, integer {7}, integer {-1}};
  EXPECT_EQ(algebraical::detail::kronecker_multiply(mixed, mixed), schoolbook(mixed, mixed));
  // A small top coefficient under large ones: its place's upper limbs lie past the packed product's end.
  const std::vector<integer> top {integer {1} << 100, integer {1}};
  EXPECT_EQ(algebraical::detail::kronecker_multiply(top, top), schoolbook(top, top));
  const std::vector<integer> one {integer {-1}};
  EXPECT_EQ(algebraical::detail::kronecker_multiply(mixed, one), schoolbook(mixed, one));
}

TEST(poly_polynomial_moves_and_sizes)
{
  // A polynomial moved from is zero over the default ring (modulo 1, for residues), and usable.
  zpoly       a {zpoly::from_integers({1, 2}, integer {7})};
  const zpoly b {std::move(a)};
  EXPECT(b == zpoly::from_integers({1, 2}, integer {7}));
  EXPECT(a.is_zero() && a.context() == 1 && a.zero() == zmod {}); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  zpoly c {zpoly::from_integers({3}, integer {5})};
  c = std::move(a);
  EXPECT(c == zpoly {});
  zpoly  d     {zpoly::from_integers({4, 1}, integer {9})};
  zpoly& alias {d};
  d = std::move(alias); // a move into itself keeps the polynomial
  EXPECT(d == zpoly::from_integers({4, 1}, integer {9}));
  ipoly e {1, 2, 3};
  ipoly f {};
  f = std::move(e);
  EXPECT(f == (ipoly {1, 2, 3}) && e.is_zero()); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  // A scalar that is a coefficient of the polynomial is read before the coefficients change.
  ipoly p {2, 3};
  p *= p.coefficients()[0];
  EXPECT(p == (ipoly {4, 6}));
  // A zero coefficient gives the zero polynomial at once, whatever the degree, over its own ring.
  EXPECT(ipoly::monomial(integer {0}, std::numeric_limits<std::size_t>::max()).is_zero());
  EXPECT(zpoly::monomial(zmod(7, 7), 1000000000) == zpoly::from_integers({}, integer {7}));
  // A degree past the countable throws rather than wraps.
  EXPECT_THROWS(static_cast<void>(ipoly::monomial(integer {1}, std::numeric_limits<std::size_t>::max())),
                std::length_error);
}
