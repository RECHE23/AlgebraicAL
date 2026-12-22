// The functions of matrices on random matrices of every rank (products of random factors, zero columns): the
// determinant by Bareiss over Z, by Gauss over Q and modulo primes against cofactor expansion; the rank over Z, Q and
// modulo p; the reduced row echelon form's shape; the kernel (A · K = 0, of dimension n − rank); the inverse and the
// solution of systems by their products; the trace; and the errors: non-square matrices, shapes that do not fit, a
// singular system, a pivot that is not a unit modulo a composite, rings that differ.
#include <cstddef>
#include <cstdint>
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

  // A random m × n integer matrix of rank at most r, its entries small, a column zeroed now and then.
  imatrix random_matrix(algebraical::splitmix64& rng,
                        std::size_t              m,
                        std::size_t              n,
                        std::size_t              r)
  {
    std::vector<integer> left;
    std::vector<integer> right;
    for (std::size_t t {0}; t < m * r; ++t) {
      left.emplace_back(static_cast<std::int64_t>(below(rng, 7)) - 3);
    }
    for (std::size_t t {0}; t < r * n; ++t) {
      right.emplace_back(static_cast<std::int64_t>(below(rng, 7)) - 3);
    }
    imatrix out {imatrix::from_integers(m, r, left, {}) * imatrix::from_integers(r, n, right, {})};
    if (n > 0 && below(rng, 4) == 0) {
      const std::size_t column {below(rng, n)};
      for (std::size_t i {0}; i < m; ++i) {
        out.set(i, column, integer {});
      }
    }
    return out;
  }

  // The determinant by cofactor expansion along the first row.
  integer cofactor_determinant(const imatrix& a)
  {
    const std::size_t n {a.rows()};
    if (n == 0) {
      return integer {1};
    }
    integer out {};
    for (std::size_t c {0}; c < n; ++c) {
      std::vector<integer> minor;
      for (std::size_t i {1}; i < n; ++i) {
        for (std::size_t j {0}; j < n; ++j) {
          if (j != c) {
            minor.push_back(a(i, j));
          }
        }
      }
      const integer term {a(0, c) * cofactor_determinant(imatrix::from_integers(n - 1, n - 1, minor, {}))};
      out += (c % 2 == 0) ? term : -term;
    }
    return out;
  }

  qmatrix to_q(const imatrix& a)
  {
    std::vector<rational> entries;
    for (const integer& x : a.entries()) {
      entries.emplace_back(x);
    }
    return qmatrix {a.rows(), a.columns(), std::move(entries), {}};
  }
} // namespace

TEST(matrix_functions_determinant_rank)
{
  algebraical::splitmix64 rng {11};
  const integer           p   {13};
  for (int round {0}; round < 300; ++round) {
    const std::size_t n        {below(rng, 6)};
    const std::size_t r        {below(rng, n + 1)};
    const imatrix     a        {random_matrix(rng, n, n, r)};
    const integer     expected {cofactor_determinant(a)};
    EXPECT_EQ(determinant(a), expected);
    EXPECT(determinant(to_q(a)) == rational {expected});
    EXPECT(determinant(zmatrix::from_integers(n, n, a.entries(), p)) == zmod(expected, p));
    const std::size_t found {rank(a)};
    EXPECT(found <= r && found == rank(to_q(a)) && rank(zmatrix::from_integers(n, n, a.entries(), p)) <= found);
    EXPECT_EQ(expected.is_zero(), found < n);
  }
  for (int round {0}; round < 200; ++round) {
    const std::size_t m {below(rng, 6)};
    const std::size_t n {below(rng, 6)};
    const imatrix     a {random_matrix(rng, m, n, below(rng, 5))};
    EXPECT_EQ(rank(a), rank(to_q(a)));
    EXPECT_EQ(rank(a), rank(a.transpose()));
  }
  EXPECT_EQ(trace(imatrix {{1, 2}, {3, 4}}), integer {5});
  EXPECT_EQ(determinant(imatrix {{0, 1}, {1, 0}}), integer {-1});
  EXPECT(determinant(qmatrix {{0, 1}, {1, 0}}) == rational {-1});
  // A large determinant: the Hilbert-like matrix of 1 / (i + j + 1), scaled, against Q.
  std::vector<integer> big;
  for (std::size_t i {0}; i < 8; ++i) {
    for (std::size_t j {0}; j < 8; ++j) {
      big.push_back(pow(integer {static_cast<std::int64_t>(i + 2)}, j * 7));
    }
  }
  const imatrix vandermonde {imatrix::from_integers(8, 8, big, {})};
  EXPECT(rational {determinant(vandermonde)} == determinant(to_q(vandermonde)));
}

TEST(matrix_functions_echelon_kernel)
{
  algebraical::splitmix64 rng {12};
  for (int round {0}; round < 200; ++round) {
    const std::size_t m    {below(rng, 6)};
    const std::size_t n    {below(rng, 6)};
    const imatrix     a    {random_matrix(rng, m, n, below(rng, 5))};
    const qmatrix     q    {to_q(a)};
    const auto        form {rref(q)};
    // Each pivot is 1 and alone in its column; the rows past the rank are zero.
    for (std::size_t i {0}; i < form.pivots.size(); ++i) {
      for (std::size_t t {0}; t < m; ++t) {
        EXPECT(form.reduced(t, form.pivots[i]) == rational {t == i ? 1 : 0});
      }
    }
    for (std::size_t i {form.pivots.size()}; i < m; ++i) {
      for (std::size_t j {0}; j < n; ++j) {
        EXPECT(form.reduced(i, j).is_zero());
      }
    }
    const qmatrix k {kernel(q)};
    EXPECT_EQ(k.rows(), n);
    EXPECT_EQ(k.columns(), n - form.pivots.size());
    EXPECT(q * k == qmatrix(m, k.columns()));
    EXPECT_EQ(rank(k), k.columns());
    // Modulo 7 likewise.
    const zmatrix z  {zmatrix::from_integers(m, n, a.entries(), integer {7})};
    const zmatrix kz {kernel(z)};
    EXPECT(z * kz == zmatrix(m, kz.columns(), integer {7}) && kz.columns() == n - rank(z));
  }
}

TEST(matrix_functions_inverse_solve)
{
  algebraical::splitmix64 rng      {13};
  int                     inverted {0};
  for (int round {0}; round < 200; ++round) {
    const std::size_t n {below(rng, 5)};
    const imatrix     a {random_matrix(rng, n, n, n)};
    const qmatrix     q {to_q(a)};
    const imatrix     b {random_matrix(rng, n, 2, 2)};
    if (determinant(a).is_zero()) {
      EXPECT_THROWS(static_cast<void>(inverse(q)), std::domain_error);
      EXPECT_THROWS(static_cast<void>(solve(q, to_q(b))), std::domain_error);
      continue;
    }
    ++inverted;
    const qmatrix inv {inverse(q)};
    EXPECT(inv * q == qmatrix::identity(n) && q * inv == qmatrix::identity(n));
    EXPECT(determinant(inv) == rational {1} / determinant(q));
    const qmatrix x {solve(q, to_q(b))};
    EXPECT(q * x == to_q(b));
    const integer p {1000003};
    if (!(determinant(a) % p).is_zero()) {
      const zmatrix z {zmatrix::from_integers(n, n, a.entries(), p)};
      EXPECT(inverse(z) * z == zmatrix::identity(n, p));
    }
  }
  EXPECT(inverted > 100);
  // Singular A with a consistent-looking B whose pivot falls in B's columns.
  EXPECT_THROWS(static_cast<void>(solve(qmatrix {{1, 1}, {1, 1}}, qmatrix {{1}, {2}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(inverse(qmatrix {{1, 2}, {2, 4}})), std::domain_error);
  // A pivot that is not a unit modulo 6: no entry of the first column is one.
  const zmatrix six {zmatrix::from_integers(2, 2, {2, 1, 4, 1}, integer {6})};
  EXPECT_THROWS(static_cast<void>(inverse(six)), std::domain_error);
  EXPECT_THROWS(static_cast<void>(determinant(six)), std::domain_error);
  EXPECT(inverse(zmatrix::from_integers(2, 2, {1, 1, 0, 1}, integer {6})) ==
         zmatrix::from_integers(2, 2, {1, 5, 0, 1}, integer {6}));
  // Shapes and rings.
  EXPECT_THROWS(static_cast<void>(trace(imatrix(2, 3))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(determinant(imatrix(2, 3))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(determinant(qmatrix(3, 2))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(inverse(qmatrix(3, 2))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(solve(qmatrix(3, 2), qmatrix(3, 1))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(solve(qmatrix::identity(2), qmatrix(3, 1))), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(solve(zmatrix::identity(2, integer {5}), zmatrix(2, 1, integer {7}))),
                std::domain_error);
  EXPECT(solve(qmatrix {}, qmatrix(0, 2)) == qmatrix(0, 2));
}

TEST(matrix_functions_composite_pivots)
{
  // The last pivot of a determinant is a factor only: modulo 6 it need not be a unit.
  EXPECT(determinant(zmatrix::from_integers(1, 1, {2}, integer {6})) == zmod(2, 6));
  EXPECT(determinant(zmatrix::from_integers(2, 2, {1, 0, 0, 3}, integer {6})) == zmod(3, 6));
  EXPECT(determinant(qmatrix {{rational {1, 2}}}) == rational(1, 2));
  // An invertible matrix modulo 6 whose first entry is a zero divisor: the pivot is the unit below it.
  const zmatrix a {zmatrix::from_integers(2, 2, {2, 1, 1, 1}, integer {6})};
  EXPECT(determinant(a) == zmod(1, 6));
  EXPECT(rank(a) == 2);
  EXPECT(rref(a).reduced == zmatrix::identity(2, integer {6}));
  EXPECT(kernel(a).columns() == 0);
  const zmatrix inverse_a {inverse(a)};
  EXPECT(a * inverse_a == zmatrix::identity(2, integer {6}));
  const zmatrix b         {zmatrix::from_integers(2, 1, {5, 4}, integer {6})};
  EXPECT(a * solve(a, b) == b);
  // A singular A is reported as singular even when B holds a zero divisor where a pivot would fall.
  std::string message;
  try {
    static_cast<void>(solve(zmatrix::from_integers(2, 2, {1, 1, 1, 1}, integer {6}),
                            zmatrix::from_integers(2, 1, {0, 2}, integer {6})));
  }
  catch (const std::domain_error& e) {
    message = e.what();
  }
  EXPECT_EQ(message, std::string {"matrix: singular"});
  // With no unit in a column, the first nonzero entry is the pivot, and a zero divisor met there throws.
  EXPECT_THROWS(static_cast<void>(rref(zmatrix::from_integers(2, 2, {2, 1, 4, 1}, integer {6}))), std::domain_error);
}
