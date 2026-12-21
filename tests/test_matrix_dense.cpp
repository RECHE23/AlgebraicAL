// The dense matrices: construction (shapes, rows of built-in integers and of entries, integer images, identities,
// the empty matrix), entries and their errors, the transpose, text, the ring operators against entrywise and
// schoolbook arithmetic, and the errors: shapes that do not fit, rows of different lengths, entries of two rings, a
// modulus that is not positive.
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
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
  using zmatrix = matrix<zmod>;

  // A draw in [0, bound), as a size (std::size_t is 32 bits wide on 32-bit targets).
  std::size_t below(algebraical::splitmix64& rng,
                    std::size_t              bound)
  {
    return static_cast<std::size_t>(rng.below(bound));
  }
} // namespace

TEST(matrix_dense_construction)
{
  const imatrix a {{1, 2, 3}, {4, 5, 6}};
  EXPECT_EQ(a.rows(), std::size_t {2});
  EXPECT_EQ(a.columns(), std::size_t {3});
  EXPECT_EQ(a(1, 2), integer {6});
  EXPECT_EQ(a.entries().size(), std::size_t {6});
  EXPECT_EQ(a.to_string(), std::string {"[[1, 2, 3], [4, 5, 6]]"});
  EXPECT(a == imatrix::from_integers(2, 3, {1, 2, 3, 4, 5, 6}, {}));
  EXPECT(a == (imatrix {{integer {1}, integer {2}, integer {3}}, {integer {4}, integer {5}, integer {6}}}));
  // Zero matrices, identities, the empty matrix.
  EXPECT(imatrix(2, 2) == imatrix::from_integers(2, 2, {0, 0, 0, 0}, {}));
  EXPECT(imatrix::identity(2) == (imatrix {{1, 0}, {0, 1}}));
  EXPECT(qmatrix::identity(0) == qmatrix {});
  EXPECT_EQ(qmatrix {}.to_string(), std::string {"[]"});
  EXPECT_EQ(imatrix(std::initializer_list<std::initializer_list<int>> {}).columns(), std::size_t {0});
  EXPECT_EQ(zmatrix(std::initializer_list<std::initializer_list<zmod>> {}).context(), integer {1});
  EXPECT_EQ(qmatrix(3, 0).rows(), std::size_t {3});
  // Rationals and residues.
  const qmatrix q {{rational {1, 2}, rational {-3}}};
  EXPECT_EQ(q.to_string(), std::string {"[[1/2, -3]]"});
  EXPECT((qmatrix({{1, -3}}) * rational {1, 2} == qmatrix {{rational {1, 2}, rational {-3, 2}}}));
  const zmatrix z {zmatrix::from_integers(2, 2, {-1, 7, 8, 3}, integer {5})};
  EXPECT_EQ(z.to_string(), std::string {"[[4, 2], [3, 3]] (mod 5)"});
  EXPECT_EQ(z.context(), integer {5});
  EXPECT(z.zero() == zmod(0, 5) && z.one() == zmod(1, 5));
  EXPECT(z == (zmatrix {{zmod {4, 5}, zmod {2, 5}}, {zmod {3, 5}, zmod {3, 5}}}));
  EXPECT(zmatrix::identity(2, integer {5}) == zmatrix::from_integers(2, 2, {1, 0, 0, 1}, integer {5}));
  EXPECT(zmatrix(1, 2, integer {3}) == zmatrix::from_integers(1, 2, {3, 6}, integer {3}));
  EXPECT(!(zmatrix(1, 1, integer {3}) == zmatrix(1, 1, integer {5})));
}

TEST(matrix_dense_errors)
{
  EXPECT_THROWS(static_cast<void>(imatrix {{1, 2}, {3}}), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(qmatrix {{rational {1}}, {rational {1}, rational {2}}}), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(imatrix::from_integers(2, 2, {1, 2, 3}, {})), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(zmatrix(1, 1, integer {0})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(zmatrix(1, 1, {zmod {1, 5}}, integer {0})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(zmatrix(1, 1, {zmod {1, 5}}, integer {7})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(zmatrix {{zmod {1, 5}, zmod {1, 7}}}), std::domain_error);
  const imatrix a {{1, 2}, {3, 4}};
  EXPECT_THROWS(static_cast<void>(a(2, 0)), std::out_of_range);
  EXPECT_THROWS(static_cast<void>(a(0, 2)), std::out_of_range);
  imatrix b {a};
  EXPECT_THROWS(b.set(0, 5, integer {1}), std::out_of_range);
  EXPECT_THROWS(static_cast<void>(a + imatrix(2, 3)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(a - imatrix(3, 2)), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(a * imatrix(3, 2)), std::invalid_argument);
  const zmatrix five  {zmatrix::identity(2, integer {5})};
  const zmatrix seven {zmatrix::identity(2, integer {7})};
  EXPECT_THROWS(static_cast<void>(five + seven), std::domain_error);
  EXPECT_THROWS(static_cast<void>(five * seven), std::domain_error);
  EXPECT_THROWS(static_cast<void>(five * zmod(1, 7)), std::domain_error);
  zmatrix c {five};
  EXPECT_THROWS(c.set(0, 0, zmod(1, 7)), std::domain_error);
}

TEST(matrix_dense_arithmetic)
{
  // Sums, differences, scalars and products against entrywise and schoolbook arithmetic on random shapes.
  algebraical::splitmix64 rng {7};
  for (int round {0}; round < 60; ++round) {
    const std::size_t    m {below(rng, 4) + 1};
    const std::size_t    k {below(rng, 4) + 1};
    const std::size_t    n {below(rng, 4) + 1};
    std::vector<integer> x;
    std::vector<integer> y;
    std::vector<integer> w;
    for (std::size_t t {0}; t < m * k; ++t) {
      x.emplace_back(static_cast<std::int64_t>(below(rng, 41)) - 20);
      y.emplace_back(static_cast<std::int64_t>(below(rng, 41)) - 20);
    }
    for (std::size_t t {0}; t < k * n; ++t) {
      w.emplace_back(static_cast<std::int64_t>(below(rng, 41)) - 20);
    }
    const imatrix a          {imatrix::from_integers(m, k, x, {})};
    const imatrix b          {imatrix::from_integers(m, k, y, {})};
    const imatrix c          {imatrix::from_integers(k, n, w, {})};
    const imatrix sum        {a + b};
    const imatrix difference {a - b};
    const imatrix scaled     {integer {3} *a};
    const imatrix product    {a * c};
    for (std::size_t i {0}; i < m; ++i) {
      for (std::size_t j {0}; j < k; ++j) {
        EXPECT_EQ(sum(i, j), a(i, j) + b(i, j));
        EXPECT_EQ(difference(i, j), a(i, j) - b(i, j));
        EXPECT_EQ(scaled(i, j), integer {3} *a(i, j));
        EXPECT_EQ((-a)(i, j), -a(i, j));
        EXPECT_EQ(a.transpose()(j, i), a(i, j));
      }
      for (std::size_t j {0}; j < n; ++j) {
        integer expected {};
        for (std::size_t t {0}; t < k; ++t) {
          expected += a(i, t) * c(t, j);
        }
        EXPECT_EQ(product(i, j), expected);
      }
    }
    EXPECT(+a == a && a * integer {3} == scaled && (product.transpose() == c.transpose() * a.transpose()));
    // Modulo 11, the images agree.
    const integer eleven {11};
    EXPECT(zmatrix::from_integers(m, n, product.entries(), eleven) ==
           zmatrix::from_integers(m, k, x, eleven) * zmatrix::from_integers(k, n, w, eleven));
    EXPECT(zmatrix::from_integers(m, k, sum.entries(), eleven) ==
           zmatrix::from_integers(m, k, x, eleven) + zmatrix::from_integers(m, k, y, eleven));
    EXPECT(zmatrix::from_integers(m, k, difference.entries(), eleven) ==
           zmatrix::from_integers(m, k, x, eleven) - zmatrix::from_integers(m, k, y, eleven));
  }
  imatrix a {{1, 2}, {3, 4}};
  a.set(1, 0, integer {-7});
  EXPECT(a == (imatrix {{1, 2}, {-7, 4}}));
  // A product with an empty inner dimension is zero.
  EXPECT(imatrix(2, 0) * imatrix(0, 3) == imatrix(2, 3));
}

TEST(matrix_dense_moves_and_sizes)
{
  // A matrix moved from is the 0 × 0 matrix over the default ring: its shape agrees with its entries.
  imatrix       a {{1, 2}, {3, 4}};
  const imatrix b {std::move(a)};
  EXPECT(b == (imatrix {{1, 2}, {3, 4}}));
  EXPECT(a.rows() == 0 && a.columns() == 0 && a.entries().empty()); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  EXPECT_THROWS(static_cast<void>(a(0, 0)), std::out_of_range);
  zmatrix z {zmatrix::from_integers(1, 2, {3, 4}, integer {7})};
  zmatrix y {zmatrix::identity(1, integer {5})};
  y = std::move(z);
  EXPECT(y == zmatrix::from_integers(1, 2, {3, 4}, integer {7}));
  EXPECT(z == zmatrix {} && z.context() == 1); // NOLINT(bugprone-use-after-move,clang-analyzer-cplusplus.Move)
  zmatrix& alias {y};
  y = std::move(alias);                        // a move into itself keeps the matrix
  EXPECT(y == zmatrix::from_integers(1, 2, {3, 4}, integer {7}));
  // A scalar that is an entry of the matrix is read before the entries change.
  imatrix m {{2, 3}};
  m *= m(0, 0);
  EXPECT(m == (imatrix {{4, 6}}));
  // A shape whose entry count does not fit a size throws rather than wraps.
  constexpr std::size_t huge {(std::numeric_limits<std::size_t>::max() / 2) + 1};
  EXPECT_THROWS(static_cast<void>(imatrix(huge, 2)), std::length_error);
  EXPECT_THROWS(static_cast<void>(imatrix(huge, 0) * imatrix(0, 2)), std::length_error);
  EXPECT_THROWS(static_cast<void>(imatrix(huge, 2, std::vector<integer> {}, {})), std::length_error);
}
