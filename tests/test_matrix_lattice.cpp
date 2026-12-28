// The lattice reductions: the Hermite normal form's shape (pivots positive, entries above them reduced, zero rows
// last), its transform (U · A = H, det U = ±1) and its invariance under unimodular changes of rows; the Smith normal
// form's divisibility chain, against determinantal divisors on small matrices and |det| on square ones; the LLL
// reduction's conditions (size-reduced, Lovász's, checked on fractions), its transform, its invariance of the lattice
// (equal Hermite forms), a knapsack lattice and known values; the errors: dependent rows, a parameter out of range.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::matrix;
  using algebraical::rational;
  using imatrix = matrix<integer>;
  using qmatrix = matrix<rational>;

  // A draw in [0, bound), as a size (std::size_t is 32 bits wide on 32-bit targets).
  std::size_t below(algebraical::splitmix64& rng,
                    std::size_t              bound)
  {
    return static_cast<std::size_t>(rng.below(bound));
  }

  // A random m × n matrix of rank at most r, entries of up to `bits` bits.
  imatrix random_matrix(algebraical::splitmix64& rng,
                        std::size_t              m,
                        std::size_t              n,
                        std::size_t              r,
                        unsigned                 bits)
  {
    std::vector<integer> left;
    std::vector<integer> right;
    for (std::size_t t {0}; t < m * r; ++t) {
      left.emplace_back(static_cast<std::int64_t>(below(rng, 7)) - 3);
    }
    for (std::size_t t {0}; t < r * n; ++t) {
      right.emplace_back(static_cast<std::int64_t>(rng.next() >> (64U - bits)) - (std::int64_t {1} << (bits - 1)));
    }
    return imatrix::from_integers(m, r, left, {}) * imatrix::from_integers(r, n, right, {});
  }

  // Whether H is in Hermite normal form.
  bool is_hermite(const imatrix& h)
  {
    std::size_t column    {0};
    bool        zero_rows {false};
    for (std::size_t i {0}; i < h.rows(); ++i) {
      while (column < h.columns() && h(i, column).is_zero()) {
        for (std::size_t t {i}; t < h.rows(); ++t) {
          if (!h(t, column).is_zero()) {
            return false;
          }
        }
        ++column;
      }
      if (column == h.columns()) {
        zero_rows = true;
        continue;
      }
      if (zero_rows || h(i, column).sign() <= 0) {
        return false;
      }
      for (std::size_t t {0}; t < i; ++t) {
        if (h(t, column).is_negative() || h(t, column) >= h(i, column)) {
          return false;
        }
      }
      ++column;
    }
    return true;
  }

  // Whether a basis is LLL-reduced with δ, on fractions.
  bool is_lll_reduced(const imatrix&  b,
                      const rational& delta)
  {
    const std::size_t     m {b.rows()};
    std::vector<qmatrix>  star;
    std::vector<rational> norms;
    std::vector<rational> mu(m * m);
    for (std::size_t i {0}; i < m; ++i) {
      qmatrix row {1, b.columns()};
      for (std::size_t j {0}; j < b.columns(); ++j) {
        row.set(0, j, rational {b(i, j)});
      }
      qmatrix v {row};
      for (std::size_t j {0}; j < i; ++j) {
        mu[(i * m) + j] = (row * star[j].transpose())(0, 0) / norms[j];
        v              -= mu[(i * m) + j] * star[j];
      }
      norms.push_back((v * v.transpose())(0, 0));
      star.push_back(std::move(v));
    }
    for (std::size_t i {0}; i < m; ++i) {
      for (std::size_t j {0}; j < i; ++j) {
        if (mu[(i * m) + j] > rational {1, 2} || mu[(i * m) + j] < rational {-1, 2}) {
          return false;
        }
      }
    }
    for (std::size_t k {1}; k < m; ++k) {
      const rational& last {mu[(k * m) + k - 1]};
      if (norms[k] < (delta - (last * last)) * norms[k - 1]) {
        return false;
      }
    }
    return true;
  }

  integer absolute(const integer& x)
  {
    return x.is_negative() ? -x : x;
  }
} // namespace

TEST(matrix_lattice_hermite)
{
  algebraical::splitmix64 rng {21};
  for (int round {0}; round < 300; ++round) {
    const std::size_t m   {below(rng, 6)};
    const std::size_t n   {below(rng, 6)};
    const imatrix     a   {random_matrix(rng, m, n, below(rng, 5), round % 3 == 0 ? 40U : 6U)};
    const auto        out {hermite_with_transform(a)};
    EXPECT(is_hermite(out.form));
    EXPECT(out.form == hermite_form(a));
    EXPECT(out.transform * a == out.form);
    EXPECT(m == 0 || absolute(determinant(out.transform)) == integer {1});
    EXPECT_EQ(rank(a), rank(out.form));
    // A unimodular change of rows (an exchange, a row added to another) keeps the form.
    if (m >= 2) {
      imatrix changed {a};
      for (std::size_t j {0}; j < n; ++j) {
        changed.set(0, j, a(1, j));
        changed.set(1, j, a(0, j) + (integer {3} *a(1, j)));
      }
      EXPECT(hermite_form(changed) == out.form);
    }
    // On a square regular matrix the pivots' product is |det|.
    if (m == n) {
      integer product {1};
      for (std::size_t k {0}; k < m; ++k) {
        product *= out.form(k, k);
      }
      EXPECT_EQ(product, absolute(determinant(a)));
    }
  }
  EXPECT(hermite_form(imatrix {{2, 3, 6, 2}, {5, 6, 1, 6}, {8, 3, 1, 1}}) ==
         (imatrix {{1, 0, 50, -11}, {0, 3, 28, -2}, {0, 0, 61, -13}}));
  EXPECT(hermite_form(imatrix {{-4}, {6}}) == (imatrix {{2}, {0}}));
  EXPECT(hermite_form(imatrix {{0, 0}, {0, -5}}) == (imatrix {{0, 5}, {0, 0}}));
  EXPECT(hermite_form(imatrix {}) == imatrix {});
  EXPECT(nonzero_rows(imatrix {{0, 0}, {1, 2}, {0, 0}, {0, 3}}) == (imatrix {{1, 2}, {0, 3}}));
  EXPECT(nonzero_rows(imatrix(2, 2)).rows() == 0);
  EXPECT(hermite_with_transform(imatrix(0, 3)).transform == imatrix {});
}

TEST(matrix_lattice_modular_hermite)
{
  // From 8 columns, a matrix of full column rank takes the modular method: the same form as the classical
  // elimination, on square and tall matrices, small and large entries; rank-deficient ones take the classical.
  namespace detail = algebraical::detail;
  algebraical::splitmix64 rng {20261223};
  for (int round {0}; round < 120; ++round) {
    const std::size_t n {8 + below(rng, 5)};
    const std::size_t m {n + below(rng, 4)};
    const std::size_t r {round % 10 == 0 ? n - 1 - below(rng, 3) : n};
    const imatrix     a {random_matrix(rng, m, n, r, round % 3 == 0 ? 40U : 6U)};
    EXPECT_EQ(hermite_form(a), detail::hermite(a, false, nullptr).form);
  }
  // A wide matrix (fewer rows than columns) has no full column rank: the classical elimination.
  const imatrix wide {random_matrix(rng, 5, 9, 5, 8)};
  EXPECT_EQ(hermite_form(wide), detail::hermite(wide, false, nullptr).form);
  // An unlucky prime: the identity with one diagonal entry the first prime is regular, but singular modulo that
  // prime, so the classical elimination serves.
  const algebraical::limb p {detail::word_prime_below(detail::word_prime_start + 1)};
  std::vector<integer>    unlucky(64);
  for (std::size_t k {0}; k < 8; ++k) {
    unlucky[(k * 8) + k] = integer {1};
  }
  unlucky[0] = integer {p};
  const imatrix u {8, 8, unlucky, {}};
  EXPECT(detail::independent_rows(u).empty());
  EXPECT_EQ(hermite_form(u), detail::hermite(u, false, nullptr).form);
  // A lattice whose determinant is far below the minor's: 2·I and a row of ones.
  constexpr std::size_t width {8};
  std::vector<integer>  sparse(9 * width);
  for (std::size_t k {0}; k < width; ++k) {
    sparse[(k * width) + k] = integer {2};
    sparse[(8 * width) + k] = integer {1};
  }
  const imatrix s {9, 8, sparse, {}};
  EXPECT_EQ(hermite_form(s), detail::hermite(s, false, nullptr).form);
  // The Smith form, through Hermite forms of 9 × 9 matrices: the product of its diagonal is |det|.
  const imatrix big     {random_matrix(rng, 9, 9, 9, 8)};
  const imatrix smith   {smith_form(big)};
  integer       product {1};
  for (std::size_t k {0}; k < 9; ++k) {
    product *= smith(k, k);
  }
  EXPECT_EQ(product, abs(determinant(big)));
}

TEST(matrix_lattice_smith)
{
  algebraical::splitmix64 rng {22};
  for (int round {0}; round < 200; ++round) {
    const std::size_t m {below(rng, 5)};
    const std::size_t n {below(rng, 5)};
    const imatrix     a {random_matrix(rng, m, n, below(rng, 5), 5)};
    const imatrix     s {smith_form(a)};
    EXPECT_EQ(s.rows(), m);
    EXPECT_EQ(s.columns(), n);
    const std::size_t size    {m < n ? m : n};
    std::size_t       nonzero {0};
    for (std::size_t i {0}; i < m; ++i) {
      for (std::size_t j {0}; j < n; ++j) {
        EXPECT(i == j || s(i, j).is_zero());
      }
    }
    for (std::size_t k {0}; k < size; ++k) {
      EXPECT(!s(k, k).is_negative());
      if (!s(k, k).is_zero()) {
        ++nonzero;
      }
      if (k + 1 < size && !s(k, k).is_zero()) {
        EXPECT((s(k + 1, k + 1) % s(k, k)).is_zero());
      }
    }
    EXPECT_EQ(nonzero, rank(a));
    EXPECT(smith_form(a.transpose()) == s.transpose());
    if (m == n) {
      integer product {1};
      for (std::size_t k {0}; k < m; ++k) {
        product *= s(k, k);
      }
      EXPECT_EQ(product, absolute(determinant(a)));
    }
    // d_1 is the GCD of the entries.
    if (size > 0) {
      integer g {};
      for (const integer& x : a.entries()) {
        g = gcd(g, x);
      }
      EXPECT_EQ(s(0, 0), g);
    }
  }
  EXPECT(smith_form(imatrix {{2, 0}, {0, 3}}) == (imatrix {{1, 0}, {0, 6}}));
  EXPECT(smith_form(imatrix {{0, 0}, {0, 4}}) == (imatrix {{4, 0}, {0, 0}}));
  EXPECT(smith_form(imatrix {{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}}) ==
         (imatrix {{2, 0, 0}, {0, 6, 0}, {0, 0, 12}}));
}

TEST(matrix_lattice_lll)
{
  algebraical::splitmix64 rng            {23};
  const rational          three_quarters {3, 4};
  for (int round {0}; round < 150; ++round) {
    const std::size_t m {below(rng, 5)};
    const std::size_t n {m + below(rng, 3)};
    const imatrix     a {random_matrix(rng, m, n, m, round % 2 == 0 ? 30U : 8U)};
    if (rank(a) < m) {
      EXPECT_THROWS(static_cast<void>(lll(a)), std::domain_error);
      continue;
    }
    const rational delta {round % 3 == 0 ? rational {99, 100} : three_quarters};
    const auto     out   {lll_with_transform(a, delta)};
    EXPECT(out.form == lll(a, delta));
    EXPECT(is_lll_reduced(out.form, delta));
    EXPECT(out.transform * a == out.form);
    EXPECT(m == 0 || absolute(determinant(out.transform)) == integer {1});
    EXPECT(hermite_form(out.form) == hermite_form(a));
  }
  // A knapsack lattice: its reduction finds the short vectors (SymPy's documented example).
  const imatrix knapsack {{1, 0, 0, 1345}, {0, 1, 0, 35}, {0, 0, 1, 154}};
  EXPECT(lll(knapsack) == (imatrix {{0, 9, -2, 7}, {1, 1, -9, -6}, {1, -3, -8, 8}}));
  // The size reduction's rounding is exact past 2^53 (where rounding through a float is not).
  const imatrix wide {{1, 0, 0, integer {"1322358481757401088"}}, {0, 1, 0, integer {"527254724299241688064"}},
    {0, 0, 1, integer {"16526514246734006272"}}};
  EXPECT(is_lll_reduced(lll(wide), three_quarters));
  EXPECT(lll(imatrix {}) == imatrix {});
  EXPECT(lll(imatrix {{5, 0}}) == (imatrix {{5, 0}}));
  // Errors: dependent rows (a zero row, a repeated row, more rows than columns), a parameter out of range.
  EXPECT_THROWS(static_cast<void>(lll(imatrix {{0, 0}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll(imatrix {{1, 2}, {2, 4}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll(imatrix {{1}, {2}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll(knapsack, rational {1, 4})), std::invalid_argument);
  EXPECT_THROWS(static_cast<void>(lll(knapsack, rational {1})), std::invalid_argument);
}

TEST(matrix_lattice_soft_float)
{
  using algebraical::detail::soft_add;
  using algebraical::detail::soft_div;
  using algebraical::detail::soft_float;
  using algebraical::detail::soft_less;
  using algebraical::detail::soft_mul;
  using algebraical::detail::soft_ratio;
  using algebraical::detail::soft_rounded;
  using algebraical::detail::soft_sub;
  using algebraical::detail::to_soft;
  const auto soft {[](std::int64_t x) { return to_soft(integer {x}); }};
  // Conversions: zero, a word of 64 bits (one bit too many), the top limb whole or split, the truncation.
  EXPECT(to_soft(integer {}).magnitude == 0);
  EXPECT(soft_rounded(to_soft(integer {"18446744073709551615"})) == integer {"18446744073709551614"});
  const integer two_127 {integer {1} << 127U};
  const integer two_200 {integer {1} << 200U};
  EXPECT(soft_rounded(to_soft(two_127 + integer {3})) == two_127);
  EXPECT(soft_rounded(to_soft(two_200 + integer {1})) == two_200);
  EXPECT(soft_rounded(to_soft(-two_200)) == -two_200);
  // Rounding: halves away from zero, below one half to zero.
  EXPECT(soft_rounded(soft_ratio(integer {1}, integer {2})) == integer {1});
  EXPECT(soft_rounded(soft_ratio(integer {-1}, integer {2})) == integer {-1});
  EXPECT(soft_rounded(soft_ratio(integer {2}, integer {3})) == integer {1});
  EXPECT(soft_rounded(soft_ratio(integer {1}, integer {3})).is_zero());
  EXPECT(soft_rounded(soft_ratio(integer {22}, integer {7})) == integer {3});
  // Sums: a zero term either side, a term shifted out, equal signs, opposite signs either way.
  EXPECT(soft_rounded(soft_add(soft(5), soft_float {})) == integer {5});
  EXPECT(soft_rounded(soft_add(soft_float {}, soft(5))) == integer {5});
  EXPECT(soft_rounded(soft_add(to_soft(two_200), soft(1))) == two_200);
  EXPECT(soft_rounded(soft_add(soft(5), soft(7))) == integer {12});
  EXPECT(soft_rounded(soft_sub(soft(7), soft(5))) == integer {2});
  EXPECT(soft_rounded(soft_sub(soft(5), soft(7))) == integer {-2});
  EXPECT(soft_rounded(soft_sub(soft(5), soft(5))).is_zero());
  // Products, quotients (by zero: zero), comparisons.
  EXPECT(soft_rounded(soft_mul(soft(-3), soft(7))) == integer {-21});
  EXPECT(soft_rounded(soft_mul(soft(0), soft(7))).is_zero());
  EXPECT(soft_div(soft(3), soft_float {}).magnitude == 0);
  EXPECT(soft_rounded(soft_div(soft(-91), soft(7))) == integer {-13});
  EXPECT(soft_less(soft(2), soft(3)));
  EXPECT(!soft_less(soft(3), soft(2)));
  EXPECT(!soft_less(soft(3), soft(3)));
}

TEST(matrix_lattice_lll_floating)
{
  algebraical::splitmix64 rng            {29};
  const rational          three_quarters {3, 4};
  for (int round {0}; round < 120; ++round) {
    const std::size_t m    {below(rng, 13)};
    const std::size_t n    {m + below(rng, 3)};
    const std::size_t r    {round % 10 == 0 ? m / 2 : m};
    imatrix           a    {random_matrix(rng, m, n, r, round % 3 == 1 ? 30U : 8U)};
    if (round % 3 == 0 && r == m) { // entries of some 200 bits
      a = (integer {1} << 140U) * random_matrix(rng, m, n, m, 60U) + a;
    }
    if (rank(a) < m) {
      EXPECT_THROWS(static_cast<void>(lll_floating(a)), std::domain_error);
      continue;
    }
    const rational delta {round % 4 == 0 ? rational {99, 100} : three_quarters};
    const auto     out   {lll_floating_with_transform(a, delta)};
    EXPECT(out.form == lll_floating(a, delta));
    EXPECT(is_lll_reduced(out.form, delta));
    EXPECT(out.transform * a == out.form);
    EXPECT(m == 0 || absolute(determinant(out.transform)) == integer {1});
    EXPECT(hermite_form(out.form) == hermite_form(a));
  }
  // Knapsack lattices of large weights, where the floating-point pass does the work.
  for (const std::size_t size : {std::size_t {12}, std::size_t {20}}) {
    std::vector<integer> entries;
    for (std::size_t i {0}; i < size; ++i) {
      for (std::size_t j {0}; j < size; ++j) {
        entries.emplace_back(i == j ? 1 : 0);
      }
      entries.push_back((integer {rng.next()} << 190U) + integer {rng.next()});
    }
    const imatrix knapsack {size, size + 1, entries, {}};
    const auto    out      {lll_floating_with_transform(knapsack)};
    EXPECT(is_lll_reduced(out.form, three_quarters));
    EXPECT(out.transform * knapsack == out.form);
  }
  EXPECT(lll_floating(imatrix {}) == imatrix {});
  EXPECT(lll_floating(imatrix {{5, 0}}) == (imatrix {{5, 0}}));
  EXPECT_THROWS(static_cast<void>(lll_floating(imatrix {{0, 0}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll_floating(imatrix {{1, 0}, {0, 0}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll_floating(imatrix {{1, 2}, {2, 4}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll_floating(imatrix {{1}, {2}})), std::domain_error);
  EXPECT_THROWS(static_cast<void>(lll_floating(imatrix {{1, 0}}, rational {1, 4})), std::invalid_argument);
}

TEST(matrix_lattice_l2_budget)
{
  // Out of exchanges or of rounds, the pass stops; its rows still span the lattice, which the exact reduction ends.
  using algebraical::detail::integer_rows;
  using algebraical::detail::l2_budget;
  using algebraical::detail::l2_reduction;
  const imatrix knapsack {{1, 0, 0, 1345}, {0, 1, 0, 35}, {0, 0, 1, 154}};
  for (const l2_budget budget : {l2_budget {.exchanges = 0, .rounds = 64}, l2_budget {.exchanges = 100, .rounds = 0},
                                 l2_reduction::default_budget(integer_rows {.values = knapsack.entries(), .width = 4})}) {
    integer_rows rows      {.values = knapsack.entries(), .width = 4};
    integer_rows transform {algebraical::detail::identity_rows(3)};
    l2_reduction pass      {rows, transform, true, integer {3}, integer {4}, budget};
    EXPECT(pass.run(nullptr) == (budget.exchanges > 100));
    const imatrix b        {3, 4, rows.values, {}};
    const imatrix u        {3, 3, transform.values, {}};
    EXPECT(u * knapsack == b);
    EXPECT(hermite_form(b) == hermite_form(knapsack));
  }
}
