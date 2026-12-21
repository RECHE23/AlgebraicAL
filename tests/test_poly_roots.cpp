// The roots of polynomials: over GF(p) (repeated roots, multiplicities from p-th roots, parts with no root, a large
// prime, linear polynomials), the rational roots over Z and Q (non-integer roots, signs, irreducible factors
// skipped), constants with none, and the zero polynomial, which every value roots.
#include <cstddef>
#include <stdexcept>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/poly/poly.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::polynomial;
  using algebraical::polynomial_root;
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
} // namespace

TEST(poly_roots_modular)
{
  // (x − 1)^2 · (x − 4) · (x^2 + 1) modulo 7: 1 twice, 4 once; x^2 + 1 has no root modulo 7.
  const integer seven {7};
  const auto    found {roots(to_z(ipoly {-1, 1} *ipoly {-1, 1} *ipoly {-4, 1} *ipoly {1, 0, 1} *ipoly {3}, seven))};
  EXPECT_EQ(found.size(), std::size_t {2});
  EXPECT((found[0] == polynomial_root<zmod> {.value = zmod {1, 7}, .multiplicity = 2}));
  EXPECT((found[1] == polynomial_root<zmod> {.value = zmod {4, 7}, .multiplicity = 1}));
  // x^3 · (x + 1)^3 modulo 3: multiplicity 3 through a cube root.
  const auto cube {roots(to_z(ipoly {0, 0, 0, 1} *ipoly {1, 3, 3, 1}, integer {3}))};
  EXPECT(cube.size() == 2 && cube[0].value == zmod(0, 3) && cube[1].value == zmod(2, 3) && cube[1].multiplicity == 3);
  // x^8 − 1 modulo 17: eight roots, increasing.
  const auto eighth {roots(to_z(ipoly {-1, 0, 0, 0, 0, 0, 0, 0, 1}, integer {17}))};
  EXPECT(eighth.size() == 8 && eighth.front().value == zmod(1, 17) && eighth.back().value == zmod(16, 17));
  // A large prime: x^2 − 25 modulo 2^61 − 1, roots 5 and p − 5.
  const integer p   {(integer {1} << 61) - 1};
  const auto    big {roots(to_z(ipoly {-25, 0, 1}, p))};
  EXPECT(big.size() == 2 && big[0].value == zmod(5, p) && big[1].value == zmod(p - 5, p));
  // A linear polynomial, not monic; a constant; none at all.
  const std::vector<polynomial_root<zmod>> two {{.value = zmod {2, 7}, .multiplicity = 1}};
  EXPECT(roots(to_z(ipoly {1, 3}, seven)) == two);
  EXPECT(roots(to_z(ipoly {5}, seven)).empty());
  EXPECT(roots(to_z(ipoly {1, 0, 1}, seven)).empty());
  // Zero; a composite modulus.
  EXPECT_THROWS(static_cast<void>(roots(zpoly {std::vector<zmod> {}, seven})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(roots(to_z(ipoly {1, 1}, integer {9}))), std::domain_error);
}

TEST(poly_roots_rational)
{
  // −6 · (2x − 3)^2 · (x + 4) · (x^2 + 1): 3/2 twice, −4 once.
  const ipoly f     {ipoly {-6} *ipoly {-3, 2} *ipoly {-3, 2} *ipoly {4, 1} *ipoly {1, 0, 1}};
  const auto  found {roots(f)};
  EXPECT_EQ(found.size(), std::size_t {2});
  EXPECT((found[0] == polynomial_root<rational> {.value = rational {-4}, .multiplicity = 1}));
  EXPECT((found[1] == polynomial_root<rational> {.value = rational {3, 2}, .multiplicity = 2}));
  // Over Q: (x − 1/3)(x + 1/2) / 5.
  const qpoly q  {rational {-1, 30}, rational {1, 30}, rational {1, 5}};
  const auto  rq {roots(q)};
  EXPECT(rq.size() == 2 && rq[0].value == rational(-1, 2) && rq[1].value == rational(1, 3));
  // None: irreducible, constants.
  EXPECT(roots(ipoly {-2, 0, 1}).empty() && roots(ipoly {7}).empty() && roots(qpoly {rational {1, 2}}).empty());
  // Zero.
  EXPECT_THROWS(static_cast<void>(roots(ipoly {})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(roots(qpoly {})), std::domain_error);
}
