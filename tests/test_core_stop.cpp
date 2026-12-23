// Stopping long computations: a stop flag set beforehand stops factor, ECM, the quadratic sieve and the discrete
// logarithm at their first poll; a null flag never stops anything; division by zero has its own exception type.
#include <atomic>
#include <cstdint>
#include <stdexcept>

#include <algebraical/core/error.hpp>
#include <algebraical/core/stop.hpp>
#include <algebraical/field/gf.hpp>
#include <algebraical/integer/integer.hpp>
#include <algebraical/ntheory/ecm.hpp>
#include <algebraical/ntheory/factor.hpp>
#include <algebraical/ntheory/multiplicative.hpp>
#include <algebraical/ntheory/qs.hpp>
#include <algebraical/poly/functions.hpp>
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
