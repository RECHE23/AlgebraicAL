// Stopping long computations: a stop flag set beforehand stops factor, ECM, the quadratic sieve and the discrete
// logarithm at their first poll, and so the lattice reductions, the factorisation of integer polynomials, the real and
// complex roots, the GCDs (in one variable modulo a word prime too), exact divisions and primitive parts in several
// variables, each engine of the Gröbner bases, the matrices' eliminations, the functions of the reals and their balls,
// and the arithmetic of algebraic numbers; a null flag never stops anything; division by zero has its own exception
// type.
#include <atomic>
#include <memory>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <stdexcept>
#include <vector>

#include <algebraical/core/error.hpp>
#include <algebraical/core/limb.hpp>
#include <algebraical/core/stop.hpp>
#include <algebraical/field/gf.hpp>
#include <algebraical/field/zmod.hpp>
#include <algebraical/integer/integer.hpp>
#include <algebraical/matrix/charpoly.hpp>
#include <algebraical/matrix/lattice.hpp>
#include <algebraical/ntheory/ecm.hpp>
#include <algebraical/ntheory/factor.hpp>
#include <algebraical/ntheory/multiplicative.hpp>
#include <algebraical/ntheory/primes.hpp>
#include <algebraical/ntheory/qs.hpp>
#include <algebraical/poly/algebraic.hpp>
#include <algebraical/poly/complex_algebraic.hpp>
#include <algebraical/poly/functions.hpp>
#include <algebraical/poly/groebner.hpp>
#include <algebraical/poly/multivariate_gcd.hpp>
#include <algebraical/poly/poly.hpp>
#include <algebraical/rational/rational.hpp>
#include <algebraical/real/ball.hpp>
#include <algebraical/real/functions.hpp>
#include <algebraical/real/special.hpp>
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
  // Over GF(p): each degree of the distinct-degree factorisation, each split of the equal-degree one.
  using fpoly = algebraical::polynomial<algebraical::zmod>;
  const fpoly product {fpoly::from_integers({integer {6}, integer {-5}, integer {1}}, integer {7})}; // (x − 2)(x − 3)
  EXPECT_THROWS(static_cast<void>(algebraical::factor(product * product * fpoly::from_integers({integer {3}, integer {0}, integer {0}, integer {1}}, integer {7}), &stop)),
                stopped);
  EXPECT_THROWS(algebraical::detail::equal_degree(product, 1, *std::make_unique<std::vector<fpoly>>(), &stop), stopped);
  EXPECT(algebraical::factor(product, nullptr).factors.size() == 2);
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
  // Exact division at each term, the content at each coefficient, the primitive part through both; a clear flag
  // changes nothing.
  EXPECT_THROWS(static_cast<void>(divide_if_exact(a, x + one, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::detail::exact_quotient(a, x + one, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::content(a + a, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::primitive_part(a + a, &stop)), stopped);
  {
    const std::atomic<bool> clear {false};
    EXPECT(divide_if_exact(a, x + one, &clear) == divide_if_exact(a, x + one));
    EXPECT(algebraical::content(a + a, &clear) == integer {2});
    EXPECT(algebraical::primitive_part(a + a, &clear) == a);
  }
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
  EXPECT_THROWS(static_cast<void>(divide_if_exact((fx + fy) * (fx - fy), fx + fy, &stop)), stopped);
  // Newton's interpolation of the modular GCD, at each column.
  const algebraical::ntheory::detail::modulus64 seven {7};
  const std::vector<algebraical::limb>          xs    {1, 2, 3};
  EXPECT((algebraical::detail::newton_interpolation(xs, {1, 4, 2}, seven) == std::vector<algebraical::limb> {0, 0, 1}));
  EXPECT_THROWS(static_cast<void>(algebraical::detail::newton_interpolation(xs, {1, 4, 2}, seven, &stop)), stopped);
  // The GCD in one variable modulo a word prime, at each step of each remainder and each row of each product of the
  // repeated squaring; a null flag gives the same GCD.
  {
    namespace d = algebraical::detail;
    const F                                       gx    {F::variable(0, 1, integer {65537})};
    const F                                       gone  {F::constant(algebraical::zmod {integer {1}, integer {65537}}, 1)};
    const F                                       high  {F::from_integers(1, {{.exponents = {999999}, .coefficient = integer {1}}}, integer {65537}) - gone};
    const F                                       low   {(gx * gx * gx) - gone};
    const algebraical::ntheory::detail::modulus64 m     {65537};
    const d::word_mpoly                           wh    {d::word_image(high, 65537)};
    const d::word_mpoly                           wl    {d::word_image(low, 65537)};
    const d::word_mpoly                           unit  {d::word_image(gone, 65537)};
    const std::vector<algebraical::limb>          cubic {d::word_dense(wl, 0)};
    std::vector<algebraical::limb>                rest  {d::word_dense(wh, 0)};
    EXPECT_THROWS(d::word_rem(rest, cubic, m, &stop), stopped);
    EXPECT_THROWS(static_cast<void>(d::word_gcd(d::word_dense(wh, 0), cubic, m, &stop)), stopped);
    EXPECT_THROWS(static_cast<void>(d::word_power_of_x(1000000, cubic, m, &stop)), stopped);
    EXPECT_THROWS(static_cast<void>(d::word_univariate_gcd(wh, wl, 0, m, &stop)), stopped);
    EXPECT_THROWS(static_cast<void>(d::univariate_image(wh, wl, unit, 0, m, &stop)), stopped);
    EXPECT_THROWS(static_cast<void>(gcd(high, low, &stop)), stopped);
    EXPECT(d::word_univariate_gcd(wh, wl, 0, m, nullptr) == d::word_univariate_gcd(wh, wl, 0, m));
    EXPECT(gcd(high, low, nullptr) == low); // x^3 − 1 divides x^999999 − 1
  }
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

TEST(core_stop_groebner)
{
  using algebraical::stopped;
  using algebraical::monomial_order;
  using algebraical::rational;
  using algebraical::zmod;
  namespace d = algebraical::detail;
  using Q     = algebraical::mpolynomial<rational>;
  using Z     = algebraical::mpolynomial<zmod>;
  std::atomic<bool>    stop  {true};
  const integer        p     {32003};
  const monomial_order g     {monomial_order::grevlex};
  const monomial_order lex   {monomial_order::lex};
  const auto           ideal = [](const auto& x, const auto& y, const auto& one) { return std::vector {(x * x) - y, (x * y) - one, (y * y) - x}; };
  const std::vector<Q> q_grevlex {ideal(Q::variable(0, 2, {}, g), Q::variable(1, 2, {}, g), Q::constant(rational {1}, 2, g))};
  const std::vector<Q> q_lex     {ideal(Q::variable(0, 2, {}, lex), Q::variable(1, 2, {}, lex), Q::constant(rational {1}, 2, lex))};
  const std::vector<Z> z_grevlex {ideal(Z::variable(0, 2, p, g), Z::variable(1, 2, p, g), Z::constant(zmod {integer {1}, p}, 2, g))};
  const std::vector<Z> z_lex     {ideal(Z::variable(0, 2, p, lex), Z::variable(1, 2, p, lex), Z::constant(zmod {integer {1}, p}, 2, lex))};
  // Each path of groebner_basis: F4, F4 then FGLM, the multimodular method, the probe before a change of order over Q,
  // Buchberger's algorithm (a prime past 2^62).
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<zmod>(z_grevlex, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<zmod>(z_lex, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<rational>(q_grevlex, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<rational>(q_lex, &stop)), stopped);
  const integer        big {(integer {1} << 63U) - integer {25}};
  const std::vector<Z> far {ideal(Z::variable(0, 2, big, g), Z::variable(1, 2, big, g), Z::constant(zmod {integer {1}, big}, 2, g))};
  EXPECT_THROWS(static_cast<void>(algebraical::groebner_basis<zmod>(far, &stop)), stopped);
  // Each engine alone: the normal form, Buchberger's algorithm, FGLM (and its quotient), the change of order over Q,
  // the proofs.
  EXPECT_THROWS(static_cast<void>(algebraical::normal_form<rational>(q_grevlex[0], q_grevlex, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(d::buchberger_basis<rational>(q_lex, &stop)), stopped);
  const std::vector<Z> z_basis {algebraical::groebner_basis<zmod>(z_grevlex)};
  EXPECT_THROWS(static_cast<void>(d::fglm::change_order(z_basis, lex, d::fglm::word_dimension_bound, &stop)), stopped);
  const std::vector<Q> q_basis {algebraical::groebner_basis<rational>(q_grevlex)};
  EXPECT_THROWS(static_cast<void>(d::modular_change_order(q_basis, lex, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(d::certified(q_basis, q_grevlex, &stop)), stopped);
  const std::vector<Q> q_lex_basis {algebraical::groebner_basis<rational>(q_lex)};
  EXPECT_THROWS(static_cast<void>(d::changed_order_proven(q_basis, q_lex_basis, &stop)), stopped);
  EXPECT_THROWS(static_cast<void>(d::fglm::quotient<rational> {q_basis, std::vector<d::fglm::monomial> {{0, 0}, {1, 0}, {0, 1}}, &stop}),
                stopped);
  // A null flag stops nothing.
  EXPECT(algebraical::groebner_basis<rational>(q_lex, nullptr) == q_lex_basis);
}

TEST(core_stop_matrices)
{
  // Each elimination of the matrices at its first column or prime (A-01): determinants, ranks, forms, solutions,
  // characteristic polynomials, Hermite's and Smith's forms; small (Bareiss, Berkowitz, Hermite by Bézout) and large
  // (multimodular, modular Hermite).
  using algebraical::matrix;
  using algebraical::rational;
  using algebraical::stopped;
  namespace detail = algebraical::detail;
  std::atomic<bool> set {true};
  const auto        diagonal = [](std::size_t n) {
                                 matrix<integer> a {n, n};
                                 for (std::size_t k {0}; k < n; ++k) {
                                   a.set(k, k, integer {static_cast<std::int64_t>(k + 2)});
                                   a.set(k, (k + 1) % n, integer {1});
                                 }
                                 return a;
                               };
  const matrix<integer>  small {diagonal(3)};
  const matrix<integer>  large {diagonal(20)};
  const matrix<rational> field {3, 3, {rational {2}, rational {1}, rational {}, rational {}, rational {3}, rational {1},
                                       rational {1}, rational {}, rational {4}}, {}};
  EXPECT_THROWS(static_cast<void>(determinant(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(determinant(large, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(rank(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(determinant(field, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(rank(field, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(kernel(field, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(inverse(field, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(characteristic_polynomial(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(characteristic_polynomial(large, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(characteristic_polynomial(field, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(hermite_form(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(hermite_form(large, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(hermite_with_transform(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(smith_form(small, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(detail::modular_hermite(large, integer {1}, &set)), stopped);
  // A null flag: the same answers as before.
  EXPECT_EQ(determinant(small, nullptr), determinant(small));
  EXPECT_EQ(determinant(large, nullptr), detail::bareiss(large, nullptr).determinant);
}

TEST(core_stop_powers_and_residues)
{
  // A-01: the powers of polynomials in several variables, at each term of each product (densely, packed, by the
  // heap); over GF(p), the square-free decomposition, the roots and the irreducibility test.
  using algebraical::stopped;
  using algebraical::zmod;
  using Q = algebraical::mpolynomial<integer>;
  std::atomic<bool> set {true};
  const Q           x   {Q::variable(0, 2)};
  const Q           y   {Q::variable(1, 2)};
  const Q           one {Q::constant(integer {1}, 2)};
  EXPECT_THROWS(static_cast<void>(pow(x + y + one, 3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(pow(x, std::uint64_t {1} << 20U) + y + one, 3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(pow(x, std::uint64_t {1} << 40U) + pow(y, std::uint64_t {1} << 40U) + one, 3, &set)), stopped);
  EXPECT(pow(x + one, 3, nullptr) == pow(x + one, 3));
  const integer                          p {7};
  const algebraical::polynomial<zmod>    f {algebraical::polynomial<zmod>::from_integers({integer {1}, integer {0}, integer {1}}, p)};
  EXPECT_THROWS(static_cast<void>(algebraical::square_free_decomposition(f, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::roots(f, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::is_irreducible(f, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(algebraical::roots(algebraical::polynomial<integer> {integer {-2}, integer {0}, integer {1}}, &set)), stopped);
  EXPECT(algebraical::is_irreducible(f, nullptr));
}

TEST(core_stop_reals)
{
  // A-01: the elementary and special functions, correctly rounded or of a ball, poll at each round of Ziv's loop and
  // at each term of their series.
  namespace real = algebraical::real;
  using algebraical::rational;
  using algebraical::stopped;
  using real::bigfloat;
  using real::rounding_mode;
  std::atomic<bool>   set     {true};
  constexpr auto      nearest {rounding_mode::nearest_even};
  const bigfloat      x       {rational {integer {33}, integer {10}}, 200};
  const bigfloat      y       {rational {integer {7}, integer {10}}, 200};
  const bigfloat      g       {rational {integer {123}, integer {10}}, 200};
  using unary = bigfloat (*)(const bigfloat&, std::size_t, rounding_mode, algebraical::stop_flag);
  EXPECT_THROWS(static_cast<void>(real::pi(200, nearest, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real::log_two(200, nearest, &set)), stopped);
  for (const unary f : std::initializer_list<unary> {&real::exp, &real::log, &real::sin, &real::cos, &real::tan, &real::atan, &real::sinh, &real::cosh,
                                                     &real::tanh, &real::asinh, &real::acosh}) {
    EXPECT_THROWS(static_cast<void>(f(x, 200, nearest, &set)), stopped);
  }
  for (const unary f : std::initializer_list<unary> {&real::asin, &real::acos, &real::atanh, &real::erf, &real::erfc}) {
    EXPECT_THROWS(static_cast<void>(f(y, 200, nearest, &set)), stopped);
  }
  for (const unary f : std::initializer_list<unary> {&real::gamma, &real::lgamma, &real::digamma}) {
    EXPECT_THROWS(static_cast<void>(f(g, 200, nearest, &set)), stopped);
    EXPECT_THROWS(static_cast<void>(f(-g, 200, nearest, &set)), stopped);
  }
  const real::ball b {x, bigfloat::from_parts(integer {1}, -100)};
  EXPECT_THROWS(static_cast<void>(real::exp(b, 200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real::gamma(b, 200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real::erf(b, 200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real::ball::pi(200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real::ball::log_two(200, &set)), stopped);
  // A null flag: the same answers as before.
  EXPECT(real::exp(x, 200, nearest, nullptr) == real::exp(x, 200));
  EXPECT(real::gamma(g, 200, nearest, nullptr) == real::gamma(g, 200));
  EXPECT(real::ball::pi(200, nullptr).midpoint() == real::ball::pi(200).midpoint());
}

TEST(core_stop_algebraic_numbers)
{
  // The arithmetic of real and complex algebraic numbers, at each point of its resultants, in the factorisation and
  // the isolation of their roots, and at each refinement.
  using algebraical::complex_algebraic;
  using algebraical::rational;
  using algebraical::real_algebraic;
  using algebraical::stopped;
  using P = algebraical::polynomial<integer>;
  std::atomic<bool>    set   {true};
  const P              two   {integer {-2}, integer {}, integer {1}};
  const P              three {integer {-3}, integer {}, integer {1}};
  const real_algebraic a     {real_algebraic::roots(two).back()};
  const real_algebraic b     {real_algebraic::roots(three).back()};
  const rational       half  {1, 2};
  EXPECT_THROWS(static_cast<void>(real_algebraic::roots(two, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(real_algebraic::roots(algebraical::polynomial<rational> {rational {-2}, rational {}, rational {1}}, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(sum(a, b, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(sum(a, real_algebraic {half}, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(product(a, b, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(product(a, real_algebraic {half}, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(a.reciprocal(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(a, 3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(a, -3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(root(a, 3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(a, rational {2, 3}, &set)), stopped);
  EXPECT(sum(a, b, nullptr) == a + b);
  EXPECT(product(a, b, nullptr) == a * b);
  // Balls, texts and doubles at each refinement; a comparison at each refinement of intervals that meet.
  const real_algebraic near {a + real_algebraic {rational {integer {1}, integer {1} << 100U}}};
  EXPECT_THROWS(static_cast<void>(a.to_ball(200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(a.to_string(30, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(a.to_double(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(real_algebraic::compare(a, near, &set)), stopped);
  EXPECT_EQ(real_algebraic::compare(a, near, nullptr), -1);
  EXPECT_EQ(a.to_string(30, nullptr), a.to_string(30));
  const P                 circle {integer {1}, integer {}, integer {1}};
  const complex_algebraic z      {complex_algebraic::roots(circle).front()};
  const complex_algebraic w      {complex_algebraic::roots(two).front()};
  EXPECT_THROWS(static_cast<void>(complex_algebraic::roots(circle, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::roots(algebraical::polynomial<rational> {rational {1}, rational {}, rational {1}}, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(complex_algebraic::from_index(circle, 0, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(sum(z, w, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(product(z, w, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.reciprocal(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(conj(z, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(z, 3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(pow(z, -3, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.real(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.imaginary(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(w.to_real(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(w.real(&set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.to_ball(200, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.to_string(30, &set)), stopped);
  EXPECT_THROWS(static_cast<void>(z.to_doubles(&set)), stopped);
  EXPECT(sum(z, w, nullptr) == z + w);
  EXPECT(z.imaginary(nullptr) == real_algebraic {z.imaginary()});
  EXPECT_EQ(w.to_string(30, nullptr), w.to_string(30));
}
