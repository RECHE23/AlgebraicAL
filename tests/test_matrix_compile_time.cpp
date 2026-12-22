// The matrix layer during compilation: results checked by the compiler.
#include <algebraical/field/field.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::matrix;
  using algebraical::rational;
  using algebraical::zmod;
  using imatrix = matrix<integer>;
  using qmatrix = matrix<rational>;

  // A product, a transpose, a trace and Bareiss's determinant and rank over Z.
  constexpr bool integers()
  {
    const imatrix a {{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}};
    const imatrix b {{1, 2, 3}, {4, 5, 6}, {7, 8, 9}};
    return determinant(a) == 4 && rank(b) == 2 && trace(a * b) == trace(b * a) &&
           (a * b).transpose() == b.transpose() * a;
  }

  // An inverse over Q and a kernel.
  constexpr bool rationals()
  {
    const qmatrix a {{2, 1}, {1, 3}};
    const qmatrix b {{1, 2, 3}, {2, 4, 6}};
    return inverse(a) * a == qmatrix::identity(2) && kernel(b).columns() == 2 && determinant(a) == rational {5};
  }

  // A determinant and an inverse modulo 7.
  constexpr bool residues()
  {
    const auto m {matrix<zmod>::from_integers(2, 2, {1, 2, 3, 4}, integer {7})};
    return determinant(m) == zmod(5, 7) && inverse(m) * m == matrix<zmod>::identity(2, integer {7});
  }

  // A Hermite form with its transform, a Smith form, an LLL reduction (SymPy's documented knapsack), exact and with
  // the floating-point pass, and a characteristic polynomial.
  constexpr bool lattices()
  {
    const imatrix a        {{2, 3}, {4, 5}};
    const auto    hermite  {hermite_with_transform(a)};
    const imatrix knapsack {{1, 0, 0, 1345}, {0, 1, 0, 35}, {0, 0, 1, 154}};
    return hermite.form == imatrix {{2, 0}, {0, 1}} && hermite.transform * a == hermite.form &&
           smith_form(imatrix {{2, 0}, {0, 3}}) == imatrix {{1, 0}, {0, 6}} && lll(knapsack)(0, 1) == 9 &&
           lll_floating(knapsack) == lll(knapsack) &&
           characteristic_polynomial(a) == algebraical::polynomial<integer> {-2, -7, 1};
  }

  // The multimodular characteristic polynomial (order 12) of a companion matrix, its coefficients beyond 2^64, and
  // the rationals' by clearing the denominators.
  constexpr bool polynomials()
  {
    const std::size_t    n   {12};
    const integer        big {integer {1} << 70U};
    std::vector<integer> coefficients;
    imatrix              companion(n, n);
    for (std::size_t k {0}; k < n; ++k) {
      const integer index {static_cast<std::int64_t>(k)};
      coefficients.push_back((big * index) - (index * index));
      companion.set(k, n - 1, -coefficients.back());
      if (k > 0) {
        companion.set(k, k - 1, integer {1});
      }
    }
    coefficients.emplace_back(1);
    const qmatrix q {{rational {1, 2}, 1}, {1, rational {1, 3}}};
    return characteristic_polynomial(companion) == algebraical::polynomial<integer> {std::move(coefficients), {}} &&
           characteristic_polynomial(q) == algebraical::polynomial<rational> {rational {-5, 6}, rational {-5, 6}, 1};
  }

  static_assert(integers());
  static_assert(rationals());
  static_assert(residues());
  static_assert(lattices());
  static_assert(polynomials());
} // namespace

TEST(matrix_compile_time)
{
  EXPECT(integers());
  EXPECT(rationals());
  EXPECT(residues());
  EXPECT(lattices());
  EXPECT(polynomials());
}
