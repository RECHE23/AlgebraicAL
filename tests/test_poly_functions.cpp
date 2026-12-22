// The polynomial functions: division over Q and the residues (by a unit, by a non-unit, by zero), pseudo-division's
// identity over every ring, derivatives and compositions, content and primitive parts; GCDs over Z (the subresultant
// sequence, Knuth's coprime pair, contents, signs) against Euclid's over GF(p) on random multiples of a common factor,
// over Q and over the residues; Bézout's identity and degree bounds; resultants over Z (the subresultant sequence)
// against Euclid's over Q and modulo a prime on random pairs of every degree parity; discriminants of quadratics and
// cubics, of repeated roots, and modulo a prime dividing the degree, where the derivative falls below its formal
// degree.
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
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

  // A random polynomial over the integers of degree `degree`, coefficients in (−2^bits, 2^bits).
  ipoly random_poly(algebraical::splitmix64& rng,
                    std::uint64_t            degree,
                    unsigned                 bits)
  {
    std::vector<integer> out;
    for (std::uint64_t k {0}; k <= degree; ++k) {
      const integer magnitude {rng.next() >> (64U - bits)};
      out.push_back((rng.next() & 1U) != 0 ? -magnitude : magnitude);
    }
    if (out.back().is_zero()) {
      out.back() = 1;
    }
    return ipoly {std::move(out)};
  }

  qpoly to_q(const ipoly& p)
  {
    std::vector<rational> out;
    for (const integer& c : p.coefficients()) {
      out.emplace_back(c);
    }
    return qpoly {std::move(out)};
  }

  zpoly to_z(const ipoly&   p,
             const integer& modulus)
  {
    return zpoly::from_integers(p.coefficients(), modulus);
  }
} // namespace

TEST(poly_functions_division)
{
  const qpoly a {rational(1), rational(2), rational(3), rational(4)};
  const qpoly b {rational(1), rational(2)};
  const auto  [q, r] = div_rem(a, b);
  EXPECT_EQ(q * b + r, a);
  EXPECT(r.degree() < b.degree());
  EXPECT_EQ(a / b, q);
  EXPECT_EQ(a % b, r);
  EXPECT_EQ(div_rem(b, a).quotient, qpoly {});
  EXPECT_EQ(div_rem(b, a).remainder, b);
  EXPECT_EQ((a * b) % b, qpoly {});
  EXPECT_THROWS(static_cast<void>(div_rem(a, qpoly {})), std::domain_error);

  const integer n        {12};
  const zpoly   x        {zpoly::from_integers({3, 5, 7, 11}, n)};
  const zpoly   unit_led {zpoly::from_integers({2, 5}, n)};
  const auto [zq, zr] = div_rem(x, unit_led);
  EXPECT_EQ(zq * unit_led + zr, x);
  EXPECT_EQ(div_rem(unit_led, x).remainder, unit_led);
  EXPECT_THROWS(static_cast<void>(div_rem(x, zpoly::from_integers({1, 4}, n))), std::domain_error);
  EXPECT_THROWS(static_cast<void>(div_rem(x, zpoly::from_integers({}, n))), std::domain_error);
  EXPECT_THROWS(static_cast<void>(div_rem(x, zpoly::from_integers({1, 1}, integer {13}))), std::domain_error);
  // A divisor that is not a unit but has fewer coefficients than the dividend needs no inverse.
  EXPECT_EQ(div_rem(zpoly::from_integers({1}, n), zpoly::from_integers({1, 4}, n)).quotient,
            zpoly::from_integers({}, n));
}

TEST(poly_functions_pseudo_division)
{
  algebraical::splitmix64 rng {7};
  for (std::size_t da {0}; da < 8; ++da) {
    for (std::size_t db {0}; db < 6; ++db) {
      const ipoly a {random_poly(rng, da, 20)};
      const ipoly b {random_poly(rng, db, 20)};
      const auto [q, r] = pseudo_div_rem(a, b);
      EXPECT(r.degree() < b.degree());
      const std::uint64_t delta {da >= db ? da - db + 1 : 0};
      EXPECT_EQ(q * b + r, a * pow(b.leading(), delta));
      const auto [qq, qr] = pseudo_div_rem(to_q(a), to_q(b));
      EXPECT_EQ(qq, to_q(q));
      EXPECT_EQ(qr, to_q(r));
      const integer p {1000003};
      const auto [zq, zr] = pseudo_div_rem(to_z(a, p), to_z(b, p));
      EXPECT_EQ(zq, to_z(q, p));
      EXPECT_EQ(zr, to_z(r, p));
    }
  }
  EXPECT_THROWS(static_cast<void>(pseudo_div_rem(ipoly {1, 2}, ipoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(pseudo_div_rem(qpoly {rational(1)}, qpoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(pseudo_div_rem(to_z(ipoly {1}, 5), to_z(ipoly {}, 5))), std::domain_error);
  EXPECT_THROWS(static_cast<void>(pseudo_div_rem(to_z(ipoly {1}, 5), to_z(ipoly {1}, 7))), std::domain_error);
}

TEST(poly_functions_derivative_and_composition)
{
  EXPECT_EQ(derivative(ipoly {5, -1, 0, 4}), (ipoly {-1, 0, 12}));
  EXPECT_EQ(derivative(ipoly {5}), ipoly {});
  EXPECT_EQ(derivative(ipoly {}), ipoly {});
  EXPECT_EQ(derivative(qpoly {rational(1), rational(1, 2), rational(1, 3)}), (qpoly {rational(1, 2), rational(2, 3)}));
  EXPECT_EQ(derivative(to_z(ipoly {1, 1, 0, 1}, 3)), to_z(ipoly {1}, 3)); // 3x² vanishes modulo 3

  const ipoly p {1, 0, 1};
  const ipoly q {-1, 2};
  EXPECT_EQ(compose(p, q), (ipoly {2, -4, 4}));
  EXPECT_EQ(compose(ipoly {}, q), ipoly {});
  EXPECT_EQ(compose(p, ipoly {}), (ipoly {1}));
  EXPECT_EQ(compose(to_q(p), to_q(q)), to_q(ipoly {2, -4, 4}));
  EXPECT_EQ(compose(to_z(p, 4), to_z(q, 4)), to_z(ipoly {2}, 4));
  EXPECT_THROWS(static_cast<void>(compose(to_z(p, 4), to_z(q, 5))), std::domain_error);
}

TEST(poly_functions_content)
{
  EXPECT_EQ(content(ipoly {-6, 4, -10}), 2);
  EXPECT_EQ(primitive_part(ipoly {-6, 4, -10}), (ipoly {-3, 2, -5}));
  EXPECT_EQ(content(ipoly {}), 0);
  EXPECT_EQ(primitive_part(ipoly {}), ipoly {});
  const qpoly q {rational(-3, 4), rational(9, 10)};
  EXPECT_EQ(content(q), rational(3, 20));
  EXPECT_EQ(primitive_part(q), (qpoly {rational(-5), rational(6)}));
  EXPECT_EQ(content(qpoly {}), 0);
  EXPECT_EQ(primitive_part(qpoly {}), qpoly {});
  EXPECT_EQ(monic(q), (qpoly {rational(-5, 6), rational(1)}));
  EXPECT_EQ(monic(qpoly {}), qpoly {});
  EXPECT_EQ(monic(to_z(ipoly {1, 3}, 7)), to_z(ipoly {5, 1}, 7));
  EXPECT_EQ(monic(to_z(ipoly {}, 7)), to_z(ipoly {}, 7));
  EXPECT_THROWS(static_cast<void>(monic(to_z(ipoly {1, 3}, 9))), std::domain_error);
}

TEST(poly_functions_gcd)
{
  // Knuth's pair, coprime, whose remainder sequence grows fast without the subresultants.
  const ipoly a {-5, 2, 8, -3, -3, 0, 1, 0, 1};
  const ipoly b {21, -9, -4, 0, 5, 0, 3};
  EXPECT_EQ(gcd(a, b), (ipoly {1}));
  EXPECT_EQ(gcd(b, a), (ipoly {1}));
  const ipoly g {-3, 0, 2};
  EXPECT_EQ(gcd(a * g * integer {6}, b * g * integer {-4}), g * integer {2});
  EXPECT_EQ(gcd(a * g, g), g);
  EXPECT_EQ(gcd(-g, ipoly {}), g);
  EXPECT_EQ(gcd(ipoly {}, -g), g);
  EXPECT_EQ(gcd(ipoly {}, ipoly {}), ipoly {});
  EXPECT_EQ(gcd(ipoly {-6}, ipoly {0, 4}), (ipoly {2}));

  // Random multiples of a common factor: the GCD over Z, made monic modulo a prime, is Euclid's there.
  algebraical::splitmix64 rng {11};
  const integer           p   {(integer {1} << 61) - 1};
  for (int round {0}; round < 40; ++round) {
    const ipoly common {random_poly(rng, rng.below(4), 12)};
    const ipoly u      {random_poly(rng, rng.below(7), 30) * common};
    const ipoly v      {random_poly(rng, rng.below(7), 30) * common};
    const ipoly d      {gcd(u, v)};
    EXPECT(d.leading().sign() > 0);
    EXPECT(pseudo_div_rem(u, d).remainder.is_zero());
    EXPECT(pseudo_div_rem(v, d).remainder.is_zero());
    EXPECT_EQ(monic(to_z(d, p)), gcd(to_z(u, p), to_z(v, p)));
    EXPECT_EQ(gcd(to_q(u), to_q(v)), monic(to_q(d)));
  }
  EXPECT_EQ(gcd(qpoly {}, qpoly {}), qpoly {});
  EXPECT_EQ(gcd(to_q(g), qpoly {}), monic(to_q(g)));
  EXPECT_EQ(gcd(to_z(ipoly {}, 5), to_z(ipoly {}, 5)), to_z(ipoly {}, 5));
  EXPECT_THROWS(static_cast<void>(gcd(to_z(g, 5), to_z(g, 7))), std::domain_error);
  // Modulo 4, Euclid meets 2x + 1, whose leading coefficient is no unit.
  EXPECT_THROWS(static_cast<void>(gcd(to_z(ipoly {0, 0, 1}, 4), to_z(ipoly {1, 2}, 4))), std::domain_error);
}

TEST(poly_functions_gcd_modular)
{
  using algebraical::detail::subresultant_gcd;
  algebraical::splitmix64 rng {29};
  // The subresultant sequence's GCD, times that of the contents.
  const auto reference {[](const ipoly& u,
                           const ipoly& v) {
                          const ipoly   pu {primitive_part(u)};
                          const ipoly   pv {primitive_part(v)};
                          const integer d  {gcd(content(u), content(v))};
                          return (pu.degree() >= pv.degree() ? subresultant_gcd(pu, pv) : subresultant_gcd(pv, pu)) * d;
                        }};
  for (int round {0}; round < 30; ++round) {
    ipoly common {random_poly(rng, rng.below(12), static_cast<unsigned>(1 + rng.below(60)))};
    if (round % 5 == 0) { // about 180 bits
      common = common * random_poly(rng, 2, 60) * random_poly(rng, 2, 60);
    }
    const ipoly u {random_poly(rng, 8 + rng.below(16), static_cast<unsigned>(1 + rng.below(60))) * common};
    const ipoly v {random_poly(rng, 8 + rng.below(16), static_cast<unsigned>(1 + rng.below(60))) * common};
    EXPECT_EQ(gcd(u, v), reference(u, v));
  }
  const integer first   {algebraical::detail::word_prime_start - algebraical::detail::word_prime_offsets[0]};
  const integer second  {algebraical::detail::word_prime_start - algebraical::detail::word_prime_offsets[1]};
  const ipoly   x       {0, 1};
  const ipoly   small   {primitive_part(random_poly(rng, 9, 20))};
  const ipoly   large   {primitive_part(random_poly(rng, 3, 50) * random_poly(rng, 3, 50) * random_poly(rng, 3, 50))};
  // Leading coefficients that the first prime, then the second, divides: both skipped.
  const ipoly by_first  {integer {1}, first};
  const ipoly by_second {integer {3}, second};
  EXPECT_EQ(gcd(small * by_first, small * by_second), reference(small * by_first, small * by_second));
  // The first prime unlucky (it divides the cofactors' resultant), then the second, lucky, starts afresh.
  const ipoly shifted_first {first, integer {1}};
  EXPECT_EQ(gcd(small * x, small * shifted_first), reference(small * x, small * shifted_first));
  // The second prime unlucky after the first, the GCD's coefficients needing more than one prime.
  const ipoly shifted_second {second, integer {1}};
  EXPECT_EQ(gcd(large * x, large * shifted_second), reference(large * x, large * shifted_second));
  // Both first primes unlucky: their value, small, is tried twice and fails on either operand.
  const ipoly shifted_both {first * second, integer {1}};
  EXPECT_EQ(gcd(small * x, small * shifted_both), reference(small * x, small * shifted_both));
  EXPECT_EQ(gcd(small * shifted_both, small * x), reference(small * shifted_both, small * x));
  // Coefficients of 56 bits: not tried after one prime, tried once the second repeats the value.
  const ipoly near  {ipoly::monomial(integer {1}, 8) + ipoly {integer {1}, integer {1} << 55U}};
  const ipoly ninth {ipoly::monomial(integer {1}, 9)};
  EXPECT_EQ(gcd(near * (ninth + ipoly {1}), near * (ninth + ipoly {2})), near);
  EXPECT_EQ(gcd(ninth + ipoly {1}, ninth + ipoly {2}), ipoly {1});
}

TEST(poly_functions_gcdext)
{
  algebraical::splitmix64 rng {13};
  const integer           p   {1000003};
  for (int round {0}; round < 30; ++round) {
    const ipoly common {random_poly(rng, rng.below(3), 8)};
    const ipoly u {random_poly(rng, rng.below(6), 8) * common};
    const ipoly v {random_poly(rng, rng.below(6), 8) * common};
    const auto  check = [](const auto& x, const auto& y) {
                          const auto out {gcdext(x, y)};
                          EXPECT_EQ((out.s * x) + (out.t * y), out.gcd);
                          EXPECT_EQ(out.gcd, gcd(x, y));
                          if (out.gcd.degree() < x.degree() && out.gcd.degree() < y.degree()) {
                            EXPECT(out.s.degree() < y.degree() - out.gcd.degree());
                            EXPECT(out.t.degree() < x.degree() - out.gcd.degree());
                          }
                        };
    check(to_q(u), to_q(v));
    check(to_z(u, p), to_z(v, p));
  }
  const auto both {gcdext(qpoly {}, qpoly {})};
  EXPECT(both.gcd.is_zero() && both.s == qpoly {rational(1)} && both.t.is_zero());
  const auto left {gcdext(to_z(ipoly {2, 4}, p), to_z(ipoly {}, p))};
  EXPECT_EQ(left.gcd, monic(to_z(ipoly {2, 4}, p)));
  EXPECT(left.t.is_zero());
  const auto right      {gcdext(qpoly {}, qpoly {rational(2), rational(4)})};
  EXPECT_EQ(right.t, (qpoly {rational(1, 4)}));
  const auto associates {gcdext(qpoly {rational(1), rational(1)}, qpoly {rational(2), rational(2)})};
  EXPECT(associates.s.is_zero() && associates.t == qpoly {rational(1, 2)});
  EXPECT_THROWS(static_cast<void>(gcdext(to_z(ipoly {1}, 5), to_z(ipoly {1}, 7))), std::domain_error);
}

TEST(poly_functions_resultant)
{
  // Over Z by the subresultants, over Q and modulo a prime by Euclid: one value, for every pair of degree parities.
  algebraical::splitmix64 rng {17};
  const integer           p   {(integer {1} << 89) - 1};
  for (std::size_t da {0}; da < 7; ++da) {
    for (std::size_t db {0}; db < 7; ++db) {
      ipoly a {random_poly(rng, da, 16)};
      ipoly b {random_poly(rng, db, 16)};
      if (rng.below(3) == 0 && da > 0 && db > 0) {
        const ipoly common {random_poly(rng, 1, 5)};
        a = a * common;
        b = b * common;
      }
      const integer r {resultant(a, b)};
      EXPECT_EQ(resultant(to_q(a), to_q(b)), rational {r});
      EXPECT_EQ(resultant(to_z(a, p), to_z(b, p)), zmod(r, p));
      const std::int64_t parity {(a.degree() * b.degree()) % 2};
      EXPECT_EQ(resultant(b, a), parity != 0 ? -r : r);
    }
  }
  // x³ + 2x + 1 and x⁵ + x² + 3: 221 by Sylvester's determinant (SymPy 1.14 says −221).
  EXPECT_EQ(resultant(ipoly {1, 2, 0, 1}, ipoly {3, 0, 1, 0, 0, 1}), 221);
  EXPECT_EQ(resultant(ipoly {3, 0, 1, 0, 0, 1}, ipoly {1, 2, 0, 1}), -221);
  EXPECT_EQ(resultant(ipoly {-6, 11, -6, 1}, ipoly {1, 1}), 24);
  EXPECT_EQ(resultant(ipoly {}, ipoly {1, 1}), 0);
  EXPECT_EQ(resultant(ipoly {1, 1}, ipoly {}), 0);
  EXPECT_EQ(resultant(ipoly {3}, ipoly {5}), 1);
  EXPECT_EQ(resultant(ipoly {3}, ipoly {1, 0, 1}), 9);
  EXPECT_EQ(resultant(ipoly {2, 2}, ipoly {6}), 6);
  EXPECT_EQ(resultant(ipoly {-1, 0, 1}, ipoly {1, 1}), 0);
  EXPECT_EQ(resultant(qpoly {}, qpoly {rational(1)}), 0);
  EXPECT_EQ(resultant(qpoly {rational(1)}, qpoly {}), 0);
  EXPECT_EQ(resultant(qpoly {rational(-1), rational(), rational(1)}, qpoly {rational(1), rational(1)}), 0);
  EXPECT_EQ(resultant(qpoly {rational(1, 2)}, qpoly {rational(3)}), 1);
  EXPECT_THROWS(static_cast<void>(resultant(to_z(ipoly {1}, 5), to_z(ipoly {1}, 7))), std::domain_error);
}

TEST(poly_functions_resultant_modular)
{
  // From degree 8 over Z, the multimodular resultant; over Q, Euclid's: one value, and its sign under exchange.
  algebraical::splitmix64 rng {37};
  for (int round {0}; round < 24; ++round) {
    const auto bits {static_cast<unsigned>(1 + rng.below(60))};
    ipoly      a    {random_poly(rng, 8 + rng.below(20), bits)};
    ipoly      b    {random_poly(rng, 8 + rng.below(20), static_cast<unsigned>(1 + rng.below(60)))};
    if (round % 4 == 0) { // a common factor: zero
      const ipoly common {random_poly(rng, 1 + rng.below(3), 10)};
      a = a * common;
      b = b * common;
    }
    if (round % 6 == 1) { // about 120 bits more
      a = a * random_poly(rng, 1, 60) * random_poly(rng, 1, 60);
    }
    const integer r {resultant(a, b)};
    EXPECT_EQ(resultant(to_q(a), to_q(b)), rational {r});
    EXPECT_EQ(resultant(b, a), (a.degree() * b.degree()) % 2 != 0 ? -r : r);
    if (round % 4 == 0) {
      EXPECT_EQ(r, 0);
    }
  }
  // Leading coefficients that the first prime, then the second, divides: those primes are skipped.
  const integer first  {algebraical::detail::word_prime_start - algebraical::detail::word_prime_offsets[0]};
  const integer second {algebraical::detail::word_prime_start - algebraical::detail::word_prime_offsets[1]};
  const ipoly   a      {random_poly(rng, 9, 30) * ipoly {integer {1}, first}};
  const ipoly   b      {random_poly(rng, 8, 30) * ipoly {integer {3}, second}};
  EXPECT_EQ(resultant(to_q(a), to_q(b)), rational {resultant(a, b)});
}

TEST(poly_functions_discriminant)
{
  EXPECT_EQ(discriminant(ipoly {3, 5, 2}), 25 - 24);           // b² − 4ac
  EXPECT_EQ(discriminant(ipoly {1, 1, 0, 1}), -4 - 27);        // x³ + x + 1: −4p³ − 27q²
  EXPECT_EQ(discriminant(ipoly {-6, 11, -6, 1}), 4);           // roots 1, 2, 3
  EXPECT_EQ(discriminant(ipoly {1, 0, -2, 0, 1}), 0);          // (x² − 1)²
  EXPECT_EQ(discriminant(ipoly {7, 3}), 1);
  EXPECT_EQ(discriminant(ipoly {7}), 0);
  EXPECT_EQ(discriminant(ipoly {}), 0);
  EXPECT_EQ(discriminant(ipoly {0, 0, 0, 0, 1}), 0);
  EXPECT_EQ(discriminant(ipoly {1, 0, 0, 0, 1}), 256);         // x⁴ + 1
  EXPECT_EQ(discriminant(qpoly {rational(1, 2), rational(1), rational(1, 3)}), rational(1, 3));
  EXPECT_EQ(discriminant(qpoly {rational(2)}), 0);
  // Modulo 3, (x³ + x + 1)′ = 1 is below its formal degree 2; the discriminant is still −31's residue.
  EXPECT_EQ(discriminant(to_z(ipoly {1, 1, 0, 1}, 3)), zmod(-31, 3));
  EXPECT_EQ(discriminant(to_z(ipoly {1, 1, 0, 2}, 3)), zmod(discriminant(ipoly {1, 1, 0, 2}), 3));
  EXPECT_EQ(discriminant(to_z(ipoly {1, 1, 0, 1}, 101)), zmod(-31, 101));
  EXPECT_EQ(discriminant(to_z(ipoly {0, 0, 0, 1}, 3)), zmod(0, 3));
  EXPECT_EQ(discriminant(to_z(ipoly {4}, 3)), zmod(0, 3));
  EXPECT_THROWS(static_cast<void>(discriminant(to_z(ipoly {1, 1, 2}, 4))), std::domain_error);
}

TEST(poly_functions_degenerate_operands)
{
  // An exact quotient of zero is zero, not a failure.
  const std::optional<ipoly> q {algebraical::detail::divide_if_exact(ipoly {}, ipoly {0, 1})};
  EXPECT(q.has_value() && q->is_zero());
  // The sign (−1)^(n(n − 1)/2) of the discriminant, for each degree modulo 4.
  EXPECT_EQ(discriminant(ipoly {-1, 0, 0, 0, 0, 1}), 3125);               // x⁵ − 1: n ≡ 1
  EXPECT_EQ(discriminant(ipoly {-1, 0, 0, 0, 0, 0, 1}), 46656);           // x⁶ − 1: n ≡ 2
  EXPECT_EQ(discriminant(ipoly {-1, 0, 0, 0, 0, 0, 0, 1}), -823543);      // x⁷ − 1: n ≡ 3
  EXPECT_EQ(discriminant(ipoly {-1, 0, 0, 0, 0, 0, 0, 0, 1}), -16777216); // x⁸ − 1: n ≡ 0
}
