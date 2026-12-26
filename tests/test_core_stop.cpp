// Stopping long computations: a stop flag set beforehand stops factor, ECM, the quadratic sieve and the discrete
// logarithm at their first poll, and so the lattice reductions, the factorisation of integer polynomials, the real and
// complex roots and the GCDs in several variables; a null flag never stops anything; division by zero has its own
// exception type.
#include <atomic>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <algebraical/core/error.hpp>
#include <algebraical/core/limb.hpp>
#include <algebraical/core/stop.hpp>
#include <algebraical/field/gf.hpp>
#include <algebraical/field/zmod.hpp>
#include <algebraical/integer/integer.hpp>
#include <algebraical/matrix/lattice.hpp>
#include <algebraical/ntheory/ecm.hpp>
#include <algebraical/ntheory/factor.hpp>
#include <algebraical/ntheory/multiplicative.hpp>
#include <algebraical/ntheory/primes.hpp>
#include <algebraical/ntheory/qs.hpp>
#include <algebraical/poly/functions.hpp>
#include <algebraical/poly/multivariate_gcd.hpp>
#include <algebraical/poly/poly.hpp>
#include <algebraical/rational/rational.hpp>
#include <sciforge/test/framework.hpp>

using algebraical::integer;

TEST(core_stop_flag)
{
  namespace nt = algebraical::ntheory;
  std::atomic<bool> stop {false};
  EXPECT(!algebraical::stop_requested(nullptr));
  EXPECT(!algebraical::stop_requested(&stop));
  stop.store(true);
  EXPECT(algebraical::stop_requested(&stop));

  // Two primes of 70 bits: ECM's first curve, the sieve's first polynomial, factor's first factor polls.
  const integer p {nt::next_prime(integer {1} << 70U)};
  const integer q {nt::next_prime(integer {3} << 69U)};
  const integer n {p * q};
  EXPECT_THROWS(static_cast<void>(nt::factor(n, &stop)), algebraical::stopped);
  EXPECT_THROWS(static_cast<void>(nt::detail::ecm(n, nt::detail::ecm_levels, &stop)), algebraical::stopped);
  EXPECT_THROWS(static_cast<void>(nt::detail::quadratic_sieve(n, &stop)), algebraical::stopped);
  EXPECT_THROWS(static_cast<void>(nt::detail::split(n, &stop)), algebraical::stopped);
  // Within a curve (stage 1's first batch of primes) and within the sieve's elimination (its first column).
  EXPECT_THROWS(static_cast<void>(nt::detail::ecm_try(n, integer {11}, {.b1 = 1000, .b2 = 50000}, &stop)),
                algebraical::stopped);
  const nt::detail::qs_relation relation {.roots = {integer {1}}, .columns = {1}, .large = 1, .square = integer {1}};
  EXPECT_THROWS(static_cast<void>(nt::detail::qs_dependencies({relation, relation}, 2, &stop)), algebraical::stopped);
  EXPECT_THROWS(static_cast<void>(nt::totient(n, &stop)), std::runtime_error);
  // The discrete logarithm modulo the safe prime 2·1019 + 1 = 2039 runs rho only past its limit; with a limit of 2,
  // the walk polls.
  const integer prime {2039};
  const integer g     {nt::primitive_root(prime).value_or(integer {})};
  EXPECT_THROWS(static_cast<void>(nt::detail::discrete_log(algebraical::pow_mod(g, integer {777}, prime), g, prime, 2, &stop)),
                algebraical::stopped);
  EXPECT_THROWS(static_cast<void>(nt::discrete_log(integer {5}, g, n, &stop)), algebraical::stopped);

  // A flag left clear changes nothing.
  stop.store(false);
  EXPECT_EQ(nt::factor(n, &stop).size(), std::size_t {2});
  EXPECT_EQ(nt::detail::qs_dependencies({relation, relation}, 2, &stop).size(), std::size_t {1});
  EXPECT(nt::detail::discrete_log(algebraical::pow_mod(g, integer {777}, prime), g, prime, 2, &stop) == integer {777});
}

TEST(core_stop_polynomials_and_lattices)
{
  using algebraical::stopped;
  using ipoly = algebraical::polynomial<integer>;
  using qpoly = algebraical::polynomial<algebraical::rational>;
  std::atomic<bool> stop                   {true};
  // Lattice reductions: each step polls.
  const algebraical::matrix<integer> basis {3, 3, {integer {1}, integer {0}, integer {7}, integer {0}, integer {1}, integer {9},
                                                   integer {0}, integer {0}, integer {13}}, {}};
  const algebraical::rational        delta {3, 4};
  EXPECT_THROWS(static_cast<void>(algebraical::lll(basis, delta, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::lll_with_transform(basis, delta, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::lll_floating(basis, delta, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::lll_floating_with_transform(basis, delta, &stop)), stopped);
  EXPECT(algebraical::lll(basis, delta, nullptr) == algebraical::lll(basis));
  // Factorisation over Z and Q: each prime tried; van Hoeij's rounds and their reductions.
  const ipoly quartic   {ipoly {1, 0, -10, 0, 1}};
  const qpoly quartic_q {qpoly {1, 0, -10, 0, 1}};
  EXPECT_THROWS(static_cast<void>(algebraical::factor(quartic, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::factor(quartic_q, &stop)), stopped);
  // Real and complex roots: each node of the isolation, each refinement, each point of Aberth's sweeps.
  const ipoly circle   {ipoly {1, 0, 1} *ipoly {-2, 0, 1}};
  const qpoly circle_q {qpoly {-2, 0, -1, 0, 1}};
  EXPECT_THROWS(static_cast<void>(algebraical::real_root_intervals(circle, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::real_root_intervals(circle_q, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::real_roots(circle, 53, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::real_roots(circle_q, 53, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::complex_roots(circle, 53, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::complex_roots(circle_q, 53, &stop)), stopped);
  EXPECT(algebraical::detail::non_real_roots({integer {1}, integer {0}, integer {1}}, 2, 53, nullptr).size() == 2);
  EXPECT_THROWS(static_cast<void>(algebraical::detail::non_real_roots({integer {1}, integer {0}, integer {1}}, 2, 53, &stop)),
                stopped);
  // GCDs in several variables over Z (each prime, point and ξ), Q and a prime field (each remainder step).
  using P = algebraical::mpolynomial<integer>;
  const P x                                          {P::variable(0, 2)};
  const P y                                          {P::variable(1, 2)};
  const P one                                        {P::constant(integer {1}, 2)};
  const P a                                          {(x + one) * (y + one)};
  const P b                                          {(x + one) * (y - one)};
  EXPECT_THROWS(static_cast<void>(gcd(a, b, &stop)), stopped);
  const algebraical::detail::gcd_strategy heuristic  {.first_prime = 0, .tries = 6, .stop = &stop};
  EXPECT_THROWS(static_cast<void>(algebraical::detail::heuristic_gcd(a, b, heuristic)), stopped);
  const algebraical::detail::gcd_strategy remainders {.first_prime = 0, .tries = 0, .stop = &stop};
  EXPECT_THROWS(static_cast<void>(algebraical::detail::integer_gcd(a, b, remainders)), stopped);
  using Q = algebraical::mpolynomial<algebraical::rational>;
  const Q qx   {Q::variable(0, 2)};
  const Q qone {Q::constant(algebraical::rational {1}, 2)};
  EXPECT_THROWS(static_cast<void>(gcd((qx * qx) - qone, qx - qone, &stop)), stopped);
  using F = algebraical::mpolynomial<algebraical::zmod>;
  const F fx {F::variable(0, 2, integer {7})};
  const F fy {F::variable(1, 2, integer {7})};
  EXPECT_THROWS(static_cast<void>(gcd((fx + fy) * (fx + fy + fy), (fx + fy) * (fx - fy), &stop)), stopped);
  // Newton's interpolation of the modular GCD, at each column.
  const algebraical::ntheory::detail::modulus64 seven {7};
  const std::vector<algebraical::limb>          xs    {1, 2, 3};
  EXPECT((algebraical::detail::newton_interpolation(xs, {1, 4, 2}, seven) == std::vector<algebraical::limb> {0, 0, 1}));
  EXPECT_THROWS(static_cast<void>(algebraical::detail::newton_interpolation(xs, {1, 4, 2}, seven, &stop)), stopped);
}

TEST(core_division_by_zero)
{
  // Its own type, a std::domain_error, for every division by zero.
  EXPECT_THROWS(static_cast<void>(integer {1} / integer {0}), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(algebraical::rational {1, 0}), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(algebraical::rational {1} / algebraical::rational {0}), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(pow(algebraical::rational {0}, -2)), algebraical::division_by_zero);
  EXPECT_THROWS(static_cast<void>(inverse(algebraical::gf<7> {0})), std::domain_error);
  // pow builds its result canonical: (−2/3)^−3 = −27/8.
  EXPECT_EQ(pow(algebraical::rational {-2, 3}, -3), (algebraical::rational {-27, 8}));
  EXPECT_EQ(pow(algebraical::rational {-2, 3}, 0), algebraical::rational {1});
}
