// The polynomial layer during compilation: results checked by the compiler.
#include <optional>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using ipoly = polynomial<integer>;

  // A product by Kronecker's substitution, (x + 1)^4 · (x − 1)^4 = (x² − 1)^4, and its derivative.
  constexpr bool arithmetic()
  {
    const ipoly up   {ipoly {1, 1} *ipoly {1, 1} *ipoly {1, 1} *ipoly {1, 1}};
    const ipoly down {ipoly {-1, 1} *ipoly {-1, 1} *ipoly {-1, 1} *ipoly {-1, 1}};
    return up * down == ipoly {1, 0, -4, 0, 6, 0, -4, 0, 1} && derivative(ipoly {1, 1, 1}) == ipoly {1, 2};
  }

  // A GCD over Z (the subresultant sequence, and from degree 8 Brown's multimodular method), resultants (the
  // subresultant sequence; from degree 8 the multimodular one, res(x^8 + 1, x^8 + 3x) = 1 + 3^8) and a
  // discriminant, a division modulo 7 and Bézout's identity over Q.
  constexpr bool functions()
  {
    const ipoly                f      {-6, 11, -6, 1};
    const ipoly                g      {2, -3, 1};
    const auto                 x      {polynomial<zmod>::from_integers({1, 2, 3, 4}, integer {7})};
    const auto                 y      {polynomial<zmod>::from_integers({5, 1}, integer {7})};
    const polynomial<rational> p      {rational(1, 2), rational(-3), rational(2, 3)};
    const polynomial<rational> q      {rational(1), rational(1)};
    const auto                 bezout {gcdext(p, q)};
    const ipoly                common {1, 3, 0, 0, 0, 0, 0, 0, 1};
    const ipoly                eighth {1, 0, 0, 0, 0, 0, 0, 0, 1};
    return gcd(f * integer {4}, g * integer {6}) == ipoly {4, -6, 2} &&
           gcd(common * ipoly {2, 1}, common * ipoly {5, 1}) == common && resultant(f, ipoly {1, 1}) == 24 &&
           resultant(eighth, eighth + ipoly {-1, 3}) == 6562 &&
           discriminant(f) == 4 && (x / y) * y + (x % y) == x && bezout.s * p + bezout.t * q == bezout.gcd;
  }

  // A factorisation modulo 3 (Cantor and Zassenhaus's): x^2 − 1 = (x + 1)(x + 2).
  constexpr bool factorisation()
  {
    return factor(polynomial<zmod>::from_integers({-1, 0, 1}, integer {3})).factors.size() == 2;
  }

  // Roots modulo 5 of (x − 1) · (x − 2)^2, and the rational root of 2x − 1.
  constexpr bool root_finding()
  {
    const auto modular {roots(polynomial<zmod>::from_integers({-4, 8, -5, 1}, integer {5}))};
    return modular.size() == 2 && modular[1].multiplicity == 2 && modular[1].value == zmod(2, 5) &&
           roots(ipoly {-1, 2})[0].value == rational(1, 2);
  }

  // The real roots of x^2 − 2 isolated, and of 2x^2 − 1 at 24 bits: ±1/√2.
  constexpr bool real_root_isolation()
  {
    const auto isolated {real_root_intervals(ipoly {-2, 0, 1})};
    const auto balls    {real_roots(ipoly {-1, 0, 2}, 24)};
    return isolated.size() == 2 && isolated[0].upper <= rational {0} && balls.size() == 2 &&
           balls[1].value.contains(algebraical::real::bigfloat {0.70710678118654757}) &&
           !balls[1].value.contains(algebraical::real::bigfloat {0.7071});
  }

  // √2 from its minimal polynomial and an interval (roots() factors, past Clang's limit of constant evaluation):
  // ordered against rationals, negated, and shifted by 1/2 to a root of 4x^2 − 4x − 7.
  constexpr bool algebraic_numbers()
  {
    using algebraical::real_algebraic;
    const real_algebraic two {real_algebraic::from_interval(ipoly {-2, 0, 1}, rational {1}, rational {2})};
    return rational(7, 5) < two && two < rational(3, 2) && (-two).sign() == -1 &&
           (two + real_algebraic {rational(1, 2)}).minimal_polynomial() == ipoly {-7, -4, 4};
  }

  // A square-free decomposition over Q and irreducibility modulo 2.
  constexpr bool square_free()
  {
    const auto q {square_free_decomposition(polynomial<rational> {rational(1), rational(2), rational(1)})};
    return q.factors.size() == 1 && q.factors[0].multiplicity == 2 &&
           is_irreducible(polynomial<zmod>::from_integers({1, 1, 0, 1}, integer {2}));
  }

  // Zassenhaus's algorithm over Z, step by step (the whole of it exceeds Clang's default limit of constant evaluation,
  // spent mostly on copies of the residues' integers): x^2 − 1 ≡ (x + 1)(x + 2) modulo 3 lifted to 81 by Hensel's
  // lemma, then the lifted factors recombined.
  constexpr bool zassenhaus()
  {
    using zpoly = polynomial<zmod>;
    const std::vector<zpoly> modular {zpoly::from_integers({1, 1}, integer {3}), zpoly::from_integers({2, 1}, integer {3})};
    std::vector<zpoly>       lifted;
    algebraical::detail::hensel_lift(ipoly {-1, 0, 1}, modular, integer {3}, integer {81}, lifted, nullptr);
    std::vector<ipoly> factors;
    algebraical::detail::recombine(ipoly {-1, 0, 1}, lifted, factors, nullptr);
    return lifted[1] == zpoly::from_integers({80, 1}, integer {81}) && factors.size() == 2 &&
           factors[0] == ipoly {1, 1} && factors[1] == ipoly {-1, 1};
  }

  // Polynomials in two variables: (x + y)(x − y) = x² − y² in a dense array, (x^50 + y)(x^50 − y) by the packed heap
  // (its box is far larger than its four pairs), in graded reverse lexicographic order, and a derivative.
  constexpr bool multivariate()
  {
    using mpoly = algebraical::mpolynomial<integer>;
    constexpr auto order  {algebraical::monomial_order::grevlex};
    const mpoly    x      {mpoly::variable(0, 2, {}, order)};
    const mpoly    y      {mpoly::variable(1, 2, {}, order)};
    const mpoly    high   {pow(x, 50)};
    return (x + y) * (x - y) == (x * x) - (y * y) && (high + y) * (high - y) == (high * high) - (y * y) &&
           ((x * x) * y).derivative(0) == (x * y) * integer {2};
  }

  constexpr bool multivariate_gcd()
  {
    using mpoly = algebraical::mpolynomial<integer>;
    const mpoly x   {mpoly::variable(0, 2)};
    const mpoly y   {mpoly::variable(1, 2)};
    const mpoly sum {x + y};
    return divide_if_exact((x * x) - (y * y), x - y) == std::optional {sum} && !divide_if_exact(x * x, y).has_value() &&
           gcd((x * x) - (y * y), sum * sum) == sum;
  }

  constexpr bool groebner()
  {
    using mpoly = algebraical::mpolynomial<algebraical::rational>;
    const mpoly              x     {mpoly::variable(0, 2)};
    const mpoly              y     {mpoly::variable(1, 2)};
    const mpoly              one   {mpoly::constant(algebraical::rational {1}, 2)};
    const std::vector<mpoly> ideal {(x * x) + (y * y) - one, x - y};
    const std::vector<mpoly> basis {algebraical::groebner_basis<algebraical::rational>(ideal)};
    return basis.size() == 2 && basis[0] == x - y && basis[1] == (y * y) - mpoly::constant(algebraical::rational {1, 2}, 2);
  }

  // A normal form by that basis (apart: each constant evaluation has its own step limit).
  constexpr bool normal_form()
  {
    using mpoly = algebraical::mpolynomial<algebraical::rational>;
    const mpoly              x     {mpoly::variable(0, 2)};
    const mpoly              y     {mpoly::variable(1, 2)};
    const mpoly              half  {mpoly::constant(algebraical::rational {1, 2}, 2)};
    const std::vector<mpoly> basis {x - y, (y * y) - half};
    return algebraical::normal_form<algebraical::rational>(x * x * x, basis) == y * half;
  }

  // F4 modulo 7 in grevlex, as Buchberger's algorithm finds it.
  constexpr bool groebner_f4()
  {
    using algebraical::zmod;
    using mpoly = algebraical::mpolynomial<zmod>;
    const integer            p     {7};
    const auto               g     {algebraical::monomial_order::grevlex};
    const mpoly              x     {mpoly::variable(0, 2, p, g)};
    const mpoly              y     {mpoly::variable(1, 2, p, g)};
    const mpoly              one   {mpoly::constant(zmod {integer {1}, p}, 2, g)};
    const std::vector<mpoly> ideal {(x * x) + (y * y) - one, (x * y) - one};
    return algebraical::groebner_basis<zmod>(ideal) == algebraical::detail::buchberger_basis<zmod>(ideal);
  }

  // FGLM modulo 7 into lex, from F4's grevlex basis, as Buchberger's algorithm finds it.
  constexpr bool groebner_fglm()
  {
    using algebraical::zmod;
    using mpoly = algebraical::mpolynomial<zmod>;
    const integer            p     {7};
    const auto               l     {algebraical::monomial_order::lex};
    const mpoly              x     {mpoly::variable(0, 2, p, l)};
    const mpoly              y     {mpoly::variable(1, 2, p, l)};
    const mpoly              one   {mpoly::constant(zmod {integer {1}, p}, 2, l)};
    const std::vector<mpoly> ideal {(x * x) + (y * y) - one, (x * y) - one};
    return algebraical::groebner_basis<zmod>(ideal) == algebraical::detail::buchberger_basis<zmod>(ideal);
  }

  // The multimodular method over Q in grevlex, homogeneous, as Buchberger's algorithm finds it.
  constexpr bool groebner_modular()
  {
    using mpoly = algebraical::mpolynomial<algebraical::rational>;
    const auto               g     {algebraical::monomial_order::grevlex};
    const mpoly              x     {mpoly::variable(0, 2, {}, g)};
    const mpoly              y     {mpoly::variable(1, 2, {}, g)};
    const mpoly              half  {mpoly::constant(algebraical::rational {1, 2}, 2, g)};
    const std::vector<mpoly> ideal {(x * x) - (half * y * y), x * y};
    return algebraical::groebner_basis<algebraical::rational>(ideal) ==
           algebraical::detail::buchberger_basis<algebraical::rational>(ideal);
  }

  // A scalar that is one of the polynomial's own coefficients (copied before the first changes); a variable modulo 1,
  // where 1 = 0.
  constexpr bool multivariate_edges()
  {
    using mpoly = algebraical::mpolynomial<integer>;
    const mpoly p {(mpoly::variable(0, 2) * integer {3}) + (mpoly::variable(1, 2) * integer {5})};
    mpoly       q {p};
    q *= q.leading_coefficient();
    return q == p * integer {3} && algebraical::mpolynomial<algebraical::zmod>::variable(0, 1, integer {1}).is_zero();
  }

  static_assert(arithmetic());
  static_assert(multivariate());
  static_assert(multivariate_gcd());
  static_assert(groebner());
  static_assert(normal_form());
  static_assert(groebner_f4());
  static_assert(groebner_modular());
  static_assert(groebner_fglm());
  static_assert(multivariate_edges());
  static_assert(functions());
  static_assert(factorisation());
  static_assert(square_free());
  static_assert(root_finding());
  static_assert(real_root_isolation());
  static_assert(algebraic_numbers());
  static_assert(zassenhaus());
} // namespace

TEST(poly_compile_time)
{
  EXPECT(arithmetic());
  EXPECT(multivariate());
  EXPECT(multivariate_gcd());
  EXPECT(groebner());
  EXPECT(groebner_f4());
  EXPECT(groebner_modular());
  EXPECT(groebner_fglm());
  EXPECT(multivariate_edges());
  EXPECT(functions());
  EXPECT(factorisation());
  EXPECT(square_free());
  EXPECT(root_finding());
  EXPECT(real_root_isolation());
  EXPECT(algebraic_numbers());
  EXPECT(zassenhaus());
}
