// The factorisation of polynomials: square-free decompositions over Z (contents, signs, constants), over Q and over
// GF(p) (multiplicities that p divides, through p-th roots); factorisations over GF(p) for p = 2 (the trace), small
// odd primes, 2^61 − 1 and 2^127 − 1 (residues of two limbs); over Z by Zassenhaus's algorithm (linear and quadratic
// factors, x^n − 1, a Swinnerton-Dyer polynomial that splits modulo every prime, leading coefficients that the first
// primes divide, a polynomial that is not square-free modulo 3, large coefficients), by van Hoeij's lattice reduction
// past ten modular factors (Swinnerton-Dyer polynomials of degree 32, their products, twelve quadratics, a start
// below the reconstruction bound) and over Q; irreducibility over
// GF(p); the order of the factors; the helpers' edge cases (exact division, combinations).
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::polynomial_factorization;
  using algebraical::rational;
  using algebraical::zmod;
  using ipoly = polynomial<integer>;
  using qpoly = polynomial<rational>;
  using zpoly = polynomial<zmod>;

  zpoly to_z(const ipoly&   p,
             const integer& modulus)
  {
    return zpoly::from_integers(p.coefficients(), modulus);
  }

  qpoly to_q(const ipoly& p)
  {
    std::vector<rational> out;
    for (const integer& c : p.coefficients()) {
      out.emplace_back(c);
    }
    return qpoly {std::move(out)};
  }

  // unit · Π factor^multiplicity.
  template <class R>
  polynomial<R> expand(const polynomial_factorization<R>& f,
                       const polynomial<R>&               like)
  {
    polynomial<R> out {std::vector<R> {f.unit}, like.context()};
    for (const algebraical::polynomial_factor<R>& part : f.factors) {
      for (std::uint64_t k {0}; k < part.multiplicity; ++k) {
        out *= part.factor;
      }
    }
    return out;
  }

  // The power p^k.
  template <class R>
  polynomial<R> power(const polynomial<R>& p,
                      std::uint64_t        k)
  {
    polynomial<R> out {std::vector<R> {p.one()}, p.context()};
    for (std::uint64_t i {0}; i < k; ++i) {
      out *= p;
    }
    return out;
  }

  // A random monic polynomial of the given degree over the integers, coefficients in [−8, 8].
  ipoly random_monic(algebraical::splitmix64& rng,
                     std::uint64_t            degree)
  {
    std::vector<integer> out;
    for (std::uint64_t k {0}; k < degree; ++k) {
      out.emplace_back(static_cast<std::int64_t>(rng.below(17)) - 8);
    }
    out.emplace_back(1);
    return ipoly {std::move(out)};
  }

  // The Swinnerton-Dyer polynomial of the square roots of `radicands`: Π (x ± √a ± √b …), irreducible over Z but
  // split into factors of degree at most 2 modulo every prime. From s to s(x + √a) · s(x − √a) = E² − a · O², where
  // s(x + √a) = E + √a · O.
  ipoly swinnerton_dyer(const std::vector<std::int64_t>& radicands)
  {
    ipoly s {0, 1};
    for (const std::int64_t a : radicands) {
      const std::size_t    size {s.coefficients().size()};
      std::vector<integer> even(size);
      std::vector<integer> odd(size);
      for (std::size_t i {0}; i < size; ++i) {
        integer binomial {1};
        integer power    {1};
        for (std::size_t k {0}; k <= i; ++k) {
          const integer term {s.coefficients()[i] * binomial * power};
          if (k % 2 == 0) {
            even[i - k] += term;
          }
          else {
            odd[i - k] += term;
            power      *= integer {a};
          }
          binomial = binomial * integer {static_cast<std::uint64_t>(i - k)} / integer {static_cast<std::uint64_t>(k + 1)};
        }
      }
      const ipoly e {std::move(even)};
      const ipoly o {std::move(odd)};
      s = (e * e) - (integer {a} *o * o);
    }
    return s;
  }

  // s(x + 1).
  ipoly shifted(const ipoly& s)
  {
    return compose(s, ipoly {1, 1});
  }
} // namespace

TEST(poly_factor_square_free_integers)
{
  // 3 · (x + 1)^2 · (x + 2)^3 · (x + 3), negated: the unit −3 and the parts by multiplicity.
  const ipoly f {ipoly {-3} *power(ipoly {1, 1}, 2) * power(ipoly {2, 1}, 3) * ipoly {3, 1}};
  const auto  d {square_free_decomposition(f)};
  EXPECT_EQ(d.unit, integer {-3});
  EXPECT(d.factors.size() == 3);
  EXPECT((d.factors[0].factor == ipoly {3, 1} && d.factors[0].multiplicity == 1));
  EXPECT((d.factors[1].factor == ipoly {1, 1} && d.factors[1].multiplicity == 2));
  EXPECT((d.factors[2].factor == ipoly {2, 1} && d.factors[2].multiplicity == 3));
  EXPECT(expand(d, f) == f);
  // A pure power: no part of multiplicity 1.
  const auto pure {square_free_decomposition(power(ipoly {-1, 2}, 4))};
  EXPECT((pure.factors.size() == 1 && pure.factors[0].multiplicity == 4 && pure.factors[0].factor == ipoly {-1, 2}));
  // Zero, constants.
  EXPECT((square_free_decomposition(ipoly {}).unit.is_zero() && square_free_decomposition(ipoly {}).factors.empty()));
  EXPECT((square_free_decomposition(ipoly {-7}).unit == -7 && square_free_decomposition(ipoly {-7}).factors.empty()));
  // The rationals: monic parts, the leading coefficient as the unit.
  const qpoly q  {to_q(f) * rational {1, 6}};
  const auto  dq {square_free_decomposition(q)};
  EXPECT((dq.unit == rational {-1, 2} && dq.factors.size() == 3 && dq.factors[2].factor == to_q(ipoly {2, 1})));
  EXPECT(expand(dq, q) == q);
  EXPECT((square_free_decomposition(qpoly {}).factors.empty() && square_free_decomposition(qpoly {}).unit.is_zero()));
  EXPECT((square_free_decomposition(qpoly {rational {2, 3}}).unit == rational {2, 3}));
}

TEST(poly_factor_square_free_modular)
{
  // Modulo 3: x^2 · (x + 1)^6 · (x + 2): the 6 comes through a cube root.
  const integer three {3};
  const zpoly   f     {to_z(power(ipoly {0, 1}, 2) * power(ipoly {1, 1}, 6) * ipoly {2, 1} *ipoly {2}, three)};
  const auto    d     {square_free_decomposition(f)};
  EXPECT(d.unit == zmod(2, 3));
  EXPECT(d.factors.size() == 3);
  EXPECT((d.factors[0].factor == to_z(ipoly {2, 1}, three) && d.factors[0].multiplicity == 1));
  EXPECT((d.factors[1].factor == to_z(ipoly {0, 1}, three) && d.factors[1].multiplicity == 2));
  EXPECT((d.factors[2].factor == to_z(ipoly {1, 1}, three) && d.factors[2].multiplicity == 6));
  EXPECT(expand(d, f) == f);
  // Modulo 2: (x^2 + x + 1)^4 · (x + 1)^3, through square roots twice.
  const integer two {2};
  const zpoly   g   {to_z(power(ipoly {1, 1, 1}, 4) * power(ipoly {1, 1}, 3), two)};
  EXPECT(expand(square_free_decomposition(g), g) == g);
  EXPECT(square_free_decomposition(g).factors.back().multiplicity == 4);
  // Zero and a constant; a composite modulus.
  EXPECT((square_free_decomposition(zpoly {std::vector<zmod> {}, three}).factors.empty()));
  EXPECT((square_free_decomposition(to_z(ipoly {5}, integer {7})).unit == zmod(5, 7)));
  EXPECT_THROWS(static_cast<void>(square_free_decomposition(to_z(ipoly {1, 1}, integer {9}))), std::domain_error);
}

TEST(poly_factor_modular)
{
  // x^8 − 1 modulo 17: eight linear factors, in order.
  const integer seventeen {17};
  const zpoly   f         {to_z(ipoly {-1, 0, 0, 0, 0, 0, 0, 0, 1}, seventeen)};
  const auto    d         {factor(f)};
  EXPECT(d.factors.size() == 8 && d.unit == zmod(1, 17));
  EXPECT((d.factors[0].factor == to_z(ipoly {1, 1}, seventeen)));
  EXPECT((d.factors[7].factor == to_z(ipoly {16, 1}, seventeen)));
  EXPECT(expand(d, f) == f);
  // Modulo 2, the trace splits the two cubics; x^2 + x + 1 squared; x + 1 to the fifth.
  const integer two {2};
  const zpoly   g   {to_z(ipoly {1, 1, 0, 1} *ipoly {1, 0, 1, 1} *power(ipoly {1, 1, 1}, 2) * power(ipoly {1, 1}, 5),
                          two)};
  const auto    dg  {factor(g)};
  EXPECT(dg.factors.size() == 4 && expand(dg, g) == g);
  EXPECT((dg.factors[0].factor == to_z(ipoly {1, 1}, two) && dg.factors[0].multiplicity == 5));
  EXPECT((dg.factors[1].factor == to_z(ipoly {1, 1, 1}, two) && dg.factors[1].multiplicity == 2));
  EXPECT((dg.factors[2].factor == to_z(ipoly {1, 1, 0, 1}, two)));
  // Three quartics modulo 2: equal-degree splitting with four rounds of the trace.
  const zpoly quartics {to_z(ipoly {1, 1, 0, 0, 1} *ipoly {1, 0, 0, 1, 1} *ipoly {1, 1, 1, 1, 1}, two)};
  EXPECT(factor(quartics).factors.size() == 3 && expand(factor(quartics), quartics) == quartics);
  // Large primes: one limb and two limbs, random products.
  algebraical::splitmix64 rng {11};
  for (const integer& p : {(integer {1} << 61) - 1, (integer {1} << 127) - 1}) {
    const zpoly a       {to_z(random_monic(rng, 1), p)};
    const zpoly b       {to_z(random_monic(rng, 2), p)};
    const zpoly c       {to_z(random_monic(rng, 3), p)};
    const zpoly product {a * b * b * c * zpoly {std::vector<zmod> {zmod {3, p}}, p}};
    const auto  out     {factor(product)};
    EXPECT(expand(out, product) == product);
    for (const auto& part : out.factors) {
      EXPECT(is_irreducible(part.factor));
    }
  }
  // Zero, a constant, a composite modulus.
  EXPECT((factor(zpoly {std::vector<zmod> {}, seventeen}).unit.is_zero()));
  EXPECT((factor(to_z(ipoly {4}, seventeen)).factors.empty()));
  EXPECT_THROWS(static_cast<void>(factor(to_z(ipoly {1, 0, 1}, integer {15}))), std::domain_error);
}

TEST(poly_factor_irreducible)
{
  const integer two  {2};
  const integer five {5};
  EXPECT((is_irreducible(to_z(ipoly {1, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1}, two)) == false));
  EXPECT((is_irreducible(to_z(ipoly {1, 1, 0, 1}, two))));
  EXPECT((is_irreducible(to_z(ipoly {2, 0, 1}, five))));                           // x^2 + 2
  EXPECT((!is_irreducible(to_z(ipoly {2, 0, 1} *ipoly {3, 0, 1}, five))));         // two quadratics
  EXPECT((!is_irreducible(to_z(ipoly {2, 0, 1} *ipoly {1, 1}, five))));            // degrees 1 and 2
  EXPECT((!is_irreducible(to_z(ipoly {1, 1} *ipoly {1, 1}, five))));               // a square
  EXPECT((!is_irreducible(to_z(ipoly {3}, five))));                                // a constant
  EXPECT((is_irreducible(to_z(ipoly {4, 3}, five))));                              // linear, not monic
  EXPECT_THROWS(static_cast<void>(is_irreducible(to_z(ipoly {1, 1}, integer {6}))), std::domain_error);
}

TEST(poly_factor_van_hoeij)
{
  // Swinnerton-Dyer polynomials: 16 modular factors or more, past the threshold; irreducible.
  const ipoly sd4  {swinnerton_dyer({2, 3, 5, 7})};
  EXPECT((sd4.degree() == 16 && sd4.coefficient(0) == integer {46225}));
  const ipoly sd5  {swinnerton_dyer({2, 3, 5, 7, 11})};
  const auto  five {factor(sd5)};
  EXPECT((five.factors.size() == 1 && five.factors[0].factor == sd5 && five.unit == 1));
  // Two of them: the lattice must split the modular factors into the two true blocks.
  const ipoly two {sd4 * shifted(sd4)};
  const auto  pair {factor(two)};
  EXPECT(pair.factors.size() == 2 && expand(pair, two) == two);
  // Twelve quadratics; seven non-monic ones and a quartic, whose leading coefficient scales the traces.
  ipoly many {1};
  for (std::int64_t k {1}; k <= 12; ++k) {
    many *= ipoly {k, 0, 1};
  }
  const auto twelve {factor(many)};
  EXPECT(twelve.factors.size() == 12 && expand(twelve, many) == many);
  ipoly scaled      {1};
  for (std::int64_t k {2}; k <= 8; ++k) {
    scaled *= ipoly {1, k, k};
  }
  scaled *= ipoly {-1, 0, 0, 0, 3};
  const auto mixed {factor(scaled)};
  EXPECT(mixed.factors.size() == 8 && expand(mixed, scaled) == scaled);
  // Started at the prime itself, far below the reconstruction bound: no trace fits, the lifting goes on, and the
  // first partitions may not divide.
  for (const ipoly& f : {two, sd5, many}) {
    const algebraical::detail::modular_image image {algebraical::detail::choose_prime(f, nullptr)};
    EXPECT(image.factors.size() >= algebraical::detail::van_hoeij_threshold);
    std::vector<ipoly> out;
    algebraical::detail::van_hoeij(f, image, image.prime, out, nullptr);
    ipoly product {1};
    for (const ipoly& g : out) {
      product *= g;
    }
    EXPECT(product == f);
    EXPECT_EQ(out.size(), f == sd5 ? std::size_t {1} : (f == two ? std::size_t {2} : std::size_t {12}));
  }
  // The helpers: power sums past a factor's degree, balanced residues, bases that are not partitions.
  const auto sums {algebraical::detail::scaled_power_sums(to_z(ipoly {-2, 0, 1}, integer {101}), integer {3}, 4)};
  EXPECT((sums == std::vector<integer> {integer {0}, integer {36}, integer {0}, integer {42}})); // (±3√2)^j mod 101
  EXPECT(algebraical::detail::balanced(integer {60}, integer {101}) == integer {-41});
  EXPECT(algebraical::detail::balanced(integer {-60}, integer {101}) == integer {41});
  EXPECT(!algebraical::detail::partition_of(algebraical::matrix<integer> {{1, 1, 0}, {0, 2, 1}}).has_value());
  EXPECT(!algebraical::detail::partition_of(algebraical::matrix<integer> {{1, 0, 0}, {0, 1, 0}}).has_value());
  EXPECT(algebraical::detail::partition_of(algebraical::matrix<integer> {{1, 1, 1}}).has_value());
}

TEST(poly_factor_integers)
{
  // x^4 − 1 and x^16 − 1: the cyclotomic factors.
  const auto four {factor(ipoly {-1, 0, 0, 0, 1})};
  EXPECT(four.unit == 1 && four.factors.size() == 3);
  EXPECT((four.factors[0].factor == ipoly {-1, 1} && four.factors[1].factor == ipoly {1, 1}));
  EXPECT((four.factors[2].factor == ipoly {1, 0, 1}));
  const ipoly sixteen {ipoly::monomial(integer {1}, 16) - ipoly {1}};
  EXPECT(factor(sixteen).factors.size() == 5 && expand(factor(sixteen), sixteen) == sixteen);
  // −6x^2 + 6: the content with the sign.
  const auto six {factor(ipoly {6, 0, -6})};
  EXPECT(six.unit == -6 && six.factors.size() == 2);
  // x^4 − 10x^2 + 1 splits modulo every prime, yet is irreducible.
  const auto sd {factor(ipoly {1, 0, -10, 0, 1})};
  EXPECT((sd.factors.size() == 1 && sd.factors[0].factor == ipoly {1, 0, -10, 0, 1}));
  // Irreducible modulo the first prime tried; linear; x^2 + x + 1, a square modulo 3.
  EXPECT((factor(ipoly {1, 0, 1}).factors.size() == 1));
  EXPECT((factor(ipoly {-3, 2}).factors.size() == 1 && factor(ipoly {-3, 2}).unit == 1));
  EXPECT((factor(ipoly {1, 1, 1} *ipoly {-2, 0, 1}).factors.size() == 2));
  // Leading coefficients the first primes divide; repeated factors; mixed degrees, by degree then coefficients.
  const ipoly lead {ipoly {1, 3} *ipoly {-1, 5} *ipoly {2, 0, 15} *ipoly {1, 3}};
  const auto  dl   {factor(lead)};
  EXPECT(dl.factors.size() == 3 && expand(dl, lead) == lead);
  EXPECT((dl.factors[0].factor == ipoly {1, 3} && dl.factors[1].factor == ipoly {-1, 5}));
  EXPECT((dl.factors[0].multiplicity == 2 && dl.factors[2].factor == ipoly {2, 0, 15}));
  // Random products of monic factors, some repeated, some with large coefficients.
  algebraical::splitmix64 rng {7};
  for (int round {0}; round < 12; ++round) {
    const ipoly a       {random_monic(rng, 1 + rng.below(3))};
    const ipoly b       {random_monic(rng, 1 + rng.below(4))};
    const ipoly c       {random_monic(rng, 2) * ipoly {integer {1} << 70, integer {3}}};
    const ipoly product {a * b * a * c};
    EXPECT(expand(factor(product), product) == product);
  }
  // Zero and a constant.
  EXPECT((factor(ipoly {}).unit.is_zero() && factor(ipoly {}).factors.empty()));
  EXPECT((factor(ipoly {-12}).unit == -12 && factor(ipoly {-12}).factors.empty()));
}

TEST(poly_factor_rationals)
{
  // (x^2 − 1)/2 = 1/2 · (x − 1) · (x + 1).
  const auto half {factor(qpoly {rational {-1, 2}, rational {0}, rational {1, 2}})};
  EXPECT((half.unit == rational {1, 2} && half.factors.size() == 2));
  EXPECT((half.factors[0].factor == qpoly {rational {-1}, rational {1}}));
  // (2x + 1)^2 · (3x^2 − 1) / 5: monic factors.
  const qpoly q {to_q(ipoly {1, 2} *ipoly {1, 2} *ipoly {-1, 0, 3}) * rational {1, 5}};
  const auto  d {factor(q)};
  EXPECT((d.unit == rational {12, 5} && d.factors.size() == 2 && expand(d, q) == q));
  EXPECT((d.factors[0].factor == qpoly {rational {1, 2}, rational {1}} && d.factors[0].multiplicity == 2));
  EXPECT((factor(qpoly {}).factors.empty() && factor(qpoly {rational {3}}).unit == rational {3}));
}

TEST(poly_factor_helpers)
{
  using algebraical::detail::divide_if_exact;
  // Exact: (x + 1)(2x − 3) / (2x − 3); too short; constant terms; a leading coefficient that does not divide; a
  // remainder left; a divisor with no constant term.
  EXPECT((divide_if_exact(ipoly {1, 1} *ipoly {-3, 2}, ipoly {-3, 2}) == std::optional<ipoly> {ipoly {1, 1}}));
  EXPECT((!divide_if_exact(ipoly {1, 1}, ipoly {1, 1, 1}).has_value()));
  EXPECT((!divide_if_exact(ipoly {3, 0, 1}, ipoly {2, 1}).has_value()));
  EXPECT((!divide_if_exact(ipoly {2, 0, 3}, ipoly {1, 2}).has_value()));
  EXPECT((!divide_if_exact(ipoly {2, 0, 1}, ipoly {1, 1}).has_value()));
  EXPECT((divide_if_exact(ipoly {0, 2, 2}, ipoly {0, 1}) == std::optional<ipoly> {ipoly {2, 2}}));
  EXPECT((!divide_if_exact(ipoly {1, 2, 2}, ipoly {0, 1}).has_value()));
  // Combinations of 2 among 4, in order, then none left.
  std::vector<std::size_t> pick  {0, 1};
  std::size_t              count {1};
  while (algebraical::detail::next_combination(pick, 4)) {
    ++count;
  }
  EXPECT_EQ(count, std::size_t {6});
  EXPECT((pick == (std::vector<std::size_t> {2, 3})));
}

TEST(poly_factor_newton)
{
  using algebraical::detail::make_reducer;
  using algebraical::detail::reduce;
  // Newton's division against the schoolbook's, below and past the threshold, for products of two remainders.
  algebraical::splitmix64 rng {23};
  for (const integer& p : {integer {2}, integer {65537}, (integer {1} << 61) - 1}) {
    for (const std::uint64_t n : {std::uint64_t {3}, std::uint64_t {16}, std::uint64_t {41}}) {
      const zpoly m {to_z(random_monic(rng, n), p)};
      const auto  r {make_reducer(m)};
      for (int round {0}; round < 3; ++round) {
        const zpoly a {to_z(random_monic(rng, n - 1), p) * to_z(random_monic(rng, n - 1), p)};
        EXPECT(reduce(a, r) == a % m);
        EXPECT(reduce(a % m, r) == a % m);
      }
    }
  }
  // Large factorisations: degree 60 modulo 65537 and modulo 2, through the Frobenius table and Newton's division.
  for (const integer& p : {integer {65537}, integer {2}}) {
    zpoly product {to_z(ipoly {1}, p)};
    for (const int degree : {1, 2, 3, 5, 8, 13, 13, 15}) {
      product *= to_z(random_monic(rng, static_cast<std::uint64_t>(degree)), p);
    }
    const auto out {factor(product)};
    EXPECT(expand(out, product) == product);
    for (const auto& part : out.factors) {
      EXPECT(is_irreducible(part.factor));
    }
    EXPECT(roots(product).size() <= 60);
  }
}
