// Sparse multivariate polynomials: construction and normalisation, the three monomial orders, the ring operators
// checked by identities and against evaluation, powers, derivatives, substitution, the view in one variable, text,
// residues, and the errors.
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <algebraical/field/zmod.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::monomial_order;
  using algebraical::mpolynomial;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using P = mpolynomial<integer>;

  // A count the compiler cannot fold, so that the constant-evaluable calls below run.
  std::size_t opaque(std::size_t n)
  {
    volatile std::size_t hidden {n};
    return hidden;
  }

  P x_(std::size_t    i,
       monomial_order order = monomial_order::lex)
  {
    return P::variable(i, 3, {}, order);
  }

  P constant(std::int64_t   c,
             monomial_order order = monomial_order::lex)
  {
    return P::constant(integer {c}, 3, order);
  }

  integer at(const P&                  p,
             std::int64_t              a,
             std::int64_t              b,
             std::int64_t              c)
  {
    const std::vector<integer> point {integer {a}, integer {b}, integer {c}};
    return p(std::span<const integer> {point});
  }
} // namespace

TEST(poly_multivariate_construction)
{
  // Like monomials add, zeros drop, the terms sort.
  const P p {P::from_integers(2, {{.exponents = {0, 1}, .coefficient = integer {2}},
                                {.exponents = {1, 0}, .coefficient = integer {3}},
                                {.exponents = {0, 1}, .coefficient = integer {-2}},
                                {.exponents = {0, 0}, .coefficient = integer {5}},
                                {.exponents = {2, 0}, .coefficient = integer {0}}})};
  EXPECT(p.term_count() == 2 && p.to_string() == "3*x1 + 5" && p.variables() == 2);
  EXPECT(p.leading_coefficient() == integer {3} && p.leading_exponents()[0] == 1 && p.total_degree() == 1);
  const std::vector<std::uint64_t> one_zero {1, 0};
  const std::vector<std::uint64_t> zero_one {0, 1};
  EXPECT(p.coefficient_of(one_zero) == integer {3} && p.coefficient_of(zero_one).is_zero());
  EXPECT(p.coefficient(1) == integer {5} && p.exponents(1)[0] == 0 && !p.is_constant());
  const P zero {3};
  EXPECT(zero.is_zero() && zero.is_constant() && zero.total_degree() == -1 && zero.degree(0) == -1);
  EXPECT(zero.to_string() == "0" && constant(7).is_constant() && constant(0).is_zero());
  const P none {opaque(3)};
  EXPECT(none.is_constant() && !x_(0).is_constant());
  // Inequality in each part: ring, variables, order, monomials, coefficients.
  using Q = mpolynomial<zmod>;
  const auto seven {static_cast<std::int64_t>(opaque(7))};
  EXPECT(!(Q::variable(0, 1, integer {seven}) == Q::variable(0, 1, integer {seven - 2})));
  const Q    ru    {Q::variable(0, 2, integer {seven})};
  const Q    rv    {Q::variable(1, 2, integer {seven})};
  const zmod two   {integer {2}, integer {seven}};
  EXPECT(!(Q::variable(0, 1, integer {seven}) == Q::variable(0, 1, integer {seven}, monomial_order::grlex)));
  EXPECT(!(ru == Q::variable(0, 3, integer {seven})) && !(ru == rv));
  EXPECT(!(ru == ru * two) && ru == Q::variable(0, 2, integer {seven}));
  // Text over the residues: names, powers, a coefficient of 1 and of 3, a constant, and zero.
  const zmod             three {integer {3}, integer {seven}};
  const Q                rp    {(ru * ru * rv * three) + ru + Q::constant(two, 2)};
  const Q                rzero {opaque(2), integer {seven}};
  const std::string_view xy[]  {"x", "y"};
  EXPECT(rp.to_string(xy) == "3*x^2*y + x + 2 (mod 7)" && rzero.to_string() == "0 (mod 7)");
  EXPECT(!(none == P {opaque(2)}) && !(x_(opaque(0)) == x_(0, monomial_order::grlex)));
  EXPECT(!(x_(opaque(0)) == x_(1)) && !(x_(opaque(0)) == x_(0) * integer {2}));
  EXPECT(P {}.variables() == 0 && P {}.is_zero());
  const std::string_view names[] {"x", "y", "z"};
  EXPECT((x_(0) * x_(1) - x_(2)).to_string(names) == "x*y - z");
  EXPECT((-x_(0) + constant(1)).to_string() == "-x1 + 1");
  // A univariate polynomial in the second variable.
  const P u {P::from_univariate(polynomial<integer> {1, 0, -3}, 1, 3)};
  EXPECT(u.to_string() == "-3*x2^2 + 1" && u.degree(1) == 2 && u.degree(0) == 0);
  // Moves leave the zero polynomial in no variable.
  P moved    {x_(0)};
  P taken    {std::move(moved)};
  EXPECT(taken == x_(0));
  P assigned {};
  assigned = std::move(taken);
  EXPECT(assigned == x_(0));
}

TEST(poly_multivariate_orders)
{
  // x1 x3 against x2^2: lex x1 x3 first; grlex too (x1 before x2); grevlex x2^2 first (smaller x3 exponent).
  const std::vector<std::uint64_t> x1x3 {1, 0, 1};
  for (const monomial_order order : {monomial_order::lex, monomial_order::grlex, monomial_order::grevlex}) {
    const P    p          {x_(0, order) * x_(2, order) + x_(1, order) * x_(1, order) + x_(2, order) * x_(2, order) * x_(2, order)};
    const bool x1x3_first {p.exponents(0)[0] == 1 || p.exponents(1)[0] == 1};
    EXPECT(p.term_count() == 3 && p.coefficient_of(x1x3) == integer {1});
    if (order == monomial_order::lex) {
      EXPECT(p.exponents(0)[0] == 1 && x1x3_first);
    }
    else {
      EXPECT(p.exponents(0)[2] == 3); // the cube, of greatest total degree
    }
    if (order == monomial_order::grevlex) {
      EXPECT(p.exponents(1)[1] == 2);
    }
    if (order == monomial_order::grlex) {
      EXPECT(p.exponents(1)[0] == 1);
    }
  }
  const P lex {pow(x_(0) + x_(1) + x_(2) + constant(1), 3)};
  const P re  {lex.with_order(monomial_order::grevlex)};
  EXPECT(re.order() == monomial_order::grevlex && re.term_count() == lex.term_count() &&
         re.with_order(monomial_order::lex) == lex);
}

TEST(poly_multivariate_arithmetic)
{
  const P x    {x_(0)};
  const P y    {x_(1)};
  const P z    {x_(2)};
  const P a    {pow(x + (integer {2} *y) - constant(1), 4)};
  const P b    {pow(y - z + (integer {3} *x), 3)};
  const P c    {pow(x + y + z + constant(1), 5)};
  P       copy {x};
  copy = b; // a copy assignment
  EXPECT(copy == b && copy.term_count() == b.term_count());
  EXPECT(a * b == b * a && a * (b + c) == (a * b) + (a * c) && (a - a).is_zero() && c.term_count() == 56);
  // Against evaluation at a few points.
  for (const std::int64_t t : {-3, 0, 2, 7}) {
    EXPECT(at(a * b - c, t, 1 - t, 2 * t) == (at(a, t, 1 - t, 2 * t) * at(b, t, 1 - t, 2 * t)) - at(c, t, 1 - t, 2 * t));
  }
  EXPECT(at(c, 2, 3, 5) == integer {161051} && pow(c, 0) == constant(1) && pow(constant(0), 0) == constant(1));
  P d {a};
  d += b;
  d -= b;
  d *= b;
  EXPECT(d == a * b && +d == d && -(-d) == d);
  d *= integer {0};
  EXPECT(d.is_zero() && (a * P {3}).is_zero() && (integer {2} *x) == (x * integer {2}));
  // Cancellation in a product: (x − y)(x + y) = x² − y².
  EXPECT((x - y) * (x + y) == (x * x) - (y * y));
  // Derivatives, substitution, the coefficients in one variable.
  EXPECT(pow(x - y, 3).derivative(0) == integer {3} *pow(x - y, 2) && constant(5).derivative(2).is_zero());
  EXPECT(pow(x - y, 3).substitute(0, integer {1}) == pow(constant(1) - y, 3));
  const std::vector<P> parts {pow(x - y, 2).coefficients_in(1)};
  EXPECT(parts.size() == 3 && parts[0] == x * x && parts[1] == integer {-2} *x && parts[2] == constant(1));
  EXPECT(P {3}.coefficients_in(0).empty());
  const P g {pow(x + y + z, 2).with_order(monomial_order::grevlex)};
  EXPECT(g.coefficients_in(0)[0] == pow(y + z, 2).with_order(monomial_order::grevlex));
  EXPECT(g.derivative(2) == (integer {2} *(x + y + z)).with_order(monomial_order::grevlex));
}

TEST(poly_multivariate_rings)
{
  using Q = mpolynomial<zmod>;
  const integer seven {7};
  const Q       u     {Q::variable(0, 2, seven)};
  const Q       v     {Q::variable(1, 2, seven)};
  EXPECT(pow(u + v, 7) == pow(u, 7) + pow(v, 7) && pow(u + v, 7).to_string() == "x1^7 + x2^7 (mod 7)");
  // A derivative whose coefficient vanishes modulo 7.
  EXPECT(pow(u, 7).derivative(0).is_zero());
  const std::vector<zmod> point {zmod {integer {3}, seven}, zmod {integer {5}, seven}};
  const zmod              one   {integer {1}, seven};
  EXPECT(pow(u + v, 2)(std::span<const zmod> {point}) == one);
  using R = mpolynomial<rational>;
  const R half {R::constant(rational {integer {1}, integer {2}}, 1)};
  EXPECT((half * R::variable(0, 1)).to_string() == "1/2*x1" && (-half).to_string() == "-1/2");
}

TEST(poly_multivariate_errors)
{
  using Q = mpolynomial<zmod>;
  const Q seven {Q::variable(0, 1, integer {7})};
  const Q five  {Q::variable(0, 1, integer {5})};
  EXPECT_THROWS(static_cast<void>(seven + five), std::domain_error);
  EXPECT_THROWS(static_cast<void>(seven * Q::variable(0, 2, integer {7})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(seven * Q::variable(0, 1, integer {7}, monomial_order::grlex)), std::domain_error);
  EXPECT(!(seven == five) && seven == Q::variable(0, 1, integer {7}));
  EXPECT_THROWS(static_cast<void>(seven * zmod {integer {1}, integer {5}}), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x_(0) + P::variable(0, 2)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x_(0) * x_(0, monomial_order::grlex)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(P::variable(3, 3)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(P::from_integers(2, {{.exponents = {1}, .coefficient = integer {1}}})),
                std::invalid_argument);
  const std::vector<std::uint64_t> short_monomial {1};
  EXPECT_THROWS(static_cast<void>(x_(0).coefficient_of(short_monomial)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(x_(0).coefficient(1)), std::out_of_range);
  EXPECT_THROWS(static_cast<void>(P {3}.leading_coefficient()), std::domain_error);
  EXPECT_THROWS(static_cast<void>(P {3}.leading_exponents()), std::domain_error);
  EXPECT_THROWS(static_cast<void>(x_(0).degree(5)), std::invalid_argument);
  const std::vector<integer> short_point {integer {1}};
  EXPECT_THROWS(static_cast<void>(x_(0)(std::span<const integer> {short_point})), std::invalid_argument);
  const std::string_view one_name[]      {"x"};
  EXPECT_THROWS(static_cast<void>(x_(0).to_string(one_name)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(Q {1, integer {0}}), std::domain_error);
  // Exponents past 2^63 − 1, in a product or a total degree.
  const std::uint64_t big  {std::uint64_t {1} << 62U};
  const P             huge {P::from_integers(1, {{.exponents = {big}, .coefficient = integer {1}}})};
  EXPECT_THROWS(static_cast<void>(huge * huge), std::overflow_error);
  EXPECT_THROWS(static_cast<void>(P::from_integers(2, {{.exponents = {big, big}, .coefficient = integer {1}}})),
                std::overflow_error);
  EXPECT_THROWS(static_cast<void>(P::from_integers(1, {{.exponents = {~std::uint64_t {0}}, .coefficient = integer {1}}})),
                std::overflow_error);
}

TEST(poly_multivariate_product_paths)
{
  // Dense (a small box), packed (sparse: a box far larger than the pairs) and generic (fields past one word) products,
  // in each order, cross-checked.
  for (const monomial_order order : {monomial_order::lex, monomial_order::grlex, monomial_order::grevlex}) {
    const P x   {x_(0, order)};
    const P y   {x_(1, order)};
    const P z   {x_(2, order)};
    const P one {constant(1, order)};
    // Sparse: x^1000 + y^700 z + 1 times x^3 − z^999 + y: the box has 10^8 cells for 9 pairs.
    const P a   {pow(x, 1000) + (pow(y, 700) * z) + one};
    const P b   {pow(x, 3) - pow(z, 999) + y};
    const P ab  {a * b};
    EXPECT(ab.term_count() == 9 && ab == b * a);
    EXPECT(ab.coefficient_of(std::vector<std::uint64_t> {0, 700, 1000}) == integer {-1});
    // Dense against packed: the same product, once with a far term that defeats the dense array.
    const P c   {pow(x + y - z + one, 6)};
    const P d   {pow(x - y + (integer {2} *z), 5)};
    const P far {pow(x, 5000)};
    EXPECT((c * d) * far == (c * far) * d);
    // Generic: exponents of 2^40 do not pack in one word with the others.
    const std::uint64_t  big {std::uint64_t {1} << 40U};
    const P              e   {P::from_integers(3, {{.exponents = {big, 0, 0}, .coefficient = integer {1}},
                                                 {.exponents = {0, 1, 0}, .coefficient = integer {1}}},
                                               {}, order)};
    const P              f {P::from_integers(3, {{.exponents = {big, 0, 0}, .coefficient = integer {1}},
                                               {.exponents = {0, 1, 0}, .coefficient = integer {-1}}},
                                             {}, order)};
    const P              square {P::from_integers(3, {{.exponents = {2 * big, 0, 0}, .coefficient = integer {1}},
                                                    {.exponents = {0, 2, 0}, .coefficient = integer {-1}}},
                                                  {}, order)};
    EXPECT(e * f == square);
    // Two distinct monomials of one total degree pending at once: (x^(2^40) + y + z)(x^(2^40) − y).
    const P g        {e + z};
    const P expected {square + P::from_integers(3, {{.exponents = {big, 0, 1}, .coefficient = integer {1}}}, {}, order) -
                      (y * z)};
    EXPECT(g * f == expected);
  }
  // Residues, dense and packed: (x + y)^7 = x^7 + y^7 modulo 7, and a sparse product.
  using Q = mpolynomial<zmod>;
  const integer seven {7};
  const Q       u     {Q::variable(0, 2, seven)};
  const Q       v     {Q::variable(1, 2, seven)};
  EXPECT(pow(u + v, 7) * pow(u, 3000) == (pow(u, 7) + pow(v, 7)) * pow(u, 3000));
  EXPECT((pow(u, 4000) + v) * (pow(u, 4000) - v) == pow(u, 8000) - (v * v));
}
