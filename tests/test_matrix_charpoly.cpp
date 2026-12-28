// The characteristic polynomial by Berkowitz's algorithm: monic of degree n, its next coefficient −trace and its
// constant (−1)^n · det, Cayley and Hamilton's theorem (p(A) = 0), invariance under unimodular similarity, its images
// over Q and modulo primes and composites (the algorithm divides nowhere), known values, and a non-square matrix.
// From order 12 over Z, the multimodular polynomial (Hessenberg's form modulo primes) against Berkowitz's: dense,
// sparse (exchanges of rows, columns already reduced, a zero subdiagonal), with entries of up to 160 bits, the zero
// and identity matrices and a block diagonal one; over Q, the polynomial of d · A scaled back against Berkowitz's.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::integer;
  using algebraical::matrix;
  using algebraical::polynomial;
  using algebraical::rational;
  using algebraical::zmod;
  using imatrix = matrix<integer>;
  using ipoly   = polynomial<integer>;

  std::size_t below(algebraical::splitmix64& rng,
                    std::size_t              bound)
  {
    return static_cast<std::size_t>(rng.below(bound));
  }

  // Entries below 2^bits in absolute value (bits ≤ 63), each zero with probability zeros / 4.
  imatrix wide_matrix(algebraical::splitmix64& rng,
                      std::size_t              n,
                      unsigned                 bits,
                      std::uint64_t            zeros)
  {
    std::vector<integer> entries;
    for (std::size_t t {0}; t < n * n; ++t) {
      integer x {rng.below(std::uint64_t {1} << bits)};
      if (rng.below(4) < zeros) {
        x = integer {};
      }
      entries.push_back(rng.below(2) == 0 ? -x : x);
    }
    return imatrix {n, n, std::move(entries), {}};
  }

  imatrix random_matrix(algebraical::splitmix64& rng,
                        std::size_t              n)
  {
    std::vector<integer> entries;
    for (std::size_t t {0}; t < n * n; ++t) {
      entries.emplace_back(static_cast<std::int64_t>(below(rng, 41)) - 20);
    }
    return imatrix::from_integers(n, n, entries, {});
  }

  // p(A), by Horner's rule.
  imatrix evaluate(const ipoly&   p,
                   const imatrix& a)
  {
    imatrix out(a.rows(), a.columns());
    for (std::size_t k {p.coefficients().size()}; k > 0; --k) {
      out = (out * a) + (p.coefficients()[k - 1] * imatrix::identity(a.rows()));
    }
    return out;
  }
} // namespace

TEST(matrix_charpoly)
{
  algebraical::splitmix64 rng {31};
  for (int round {0}; round < 150; ++round) {
    const std::size_t n {below(rng, 7)};
    const imatrix     a {random_matrix(rng, n)};
    const ipoly       p {characteristic_polynomial(a)};
    EXPECT_EQ(p.degree(), static_cast<std::int64_t>(n));
    EXPECT_EQ(p.leading(), integer {1});
    EXPECT_EQ(p.coefficient(0), n % 2 == 0 ? determinant(a) : -determinant(a));
    if (n > 0) {
      EXPECT_EQ(p.coefficient(n - 1), -trace(a));
    }
    EXPECT(evaluate(p, a) == imatrix(n, n));
    // A unimodular similarity: U · A · U⁻¹, U = I + a multiple of an elementary matrix.
    if (n >= 2) {
      imatrix u {imatrix::identity(n)};
      imatrix v {imatrix::identity(n)};
      u.set(0, 1, integer {3});
      v.set(0, 1, integer {-3});
      EXPECT(characteristic_polynomial(u * a * v) == p);
    }
    // Over Q and modulo 13 and 12, the images.
    std::vector<rational> entries;
    for (const integer& x : a.entries()) {
      entries.emplace_back(x);
    }
    const polynomial<rational> q {characteristic_polynomial(matrix<rational> {n, n, std::move(entries), {}})};
    for (std::size_t k {0}; k <= n; ++k) {
      EXPECT(q.coefficient(k) == rational {p.coefficient(k)});
    }
    for (const integer& modulus : {integer {13}, integer {12}}) {
      EXPECT(characteristic_polynomial(matrix<zmod>::from_integers(n, n, a.entries(), modulus)) ==
             polynomial<zmod>::from_integers(p.coefficients(), modulus));
    }
  }
  EXPECT(characteristic_polynomial(imatrix {{1, 2}, {3, 4}}) == (ipoly {-2, -5, 1}));
  EXPECT(characteristic_polynomial(imatrix {{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}}) == (ipoly {-4, 10, -6, 1}));
  EXPECT(characteristic_polynomial(imatrix {}) == ipoly {1});
  EXPECT_THROWS(static_cast<void>(characteristic_polynomial(imatrix(2, 3))), std::invalid_argument);
}

TEST(matrix_charpoly_multimodular)
{
  using algebraical::detail::berkowitz;
  algebraical::splitmix64 rng {47};
  for (int round {0}; round < 24; ++round) {
    const std::size_t n     {12 + below(rng, 13)};
    const unsigned    bits  {static_cast<unsigned>(1 + below(rng, 63))};
    imatrix           a     {wide_matrix(rng, n, bits, rng.below(4))};
    const ipoly       p     {characteristic_polynomial(a)};
    EXPECT(p == berkowitz(a, nullptr));
    if (round % 6 == 0) { // entries of about 160 bits, so more primes
      const integer shift {integer {1} << 100U};
      a = shift * a + wide_matrix(rng, n, 60, 0);
      EXPECT(characteristic_polynomial(a) == berkowitz(a, nullptr));
    }
  }
  const std::size_t n {14};
  // The zero matrix: x^n; the identity: (x − 1)^n.
  EXPECT(characteristic_polynomial(imatrix(n, n)) == ipoly::monomial(integer {1}, n));
  ipoly power {1};
  for (std::size_t k {0}; k < n; ++k) {
    power *= ipoly {-1, 1};
  }
  EXPECT(characteristic_polynomial(imatrix::identity(n)) == power);
  // Two blocks on the diagonal: the product of their polynomials.
  const imatrix top    {wide_matrix(rng, 6, 20, 0)};
  const imatrix bottom {wide_matrix(rng, n - 6, 20, 0)};
  imatrix       blocks(n, n);
  for (std::size_t i {0}; i < n; ++i) {
    for (std::size_t j {0}; j < n; ++j) {
      if (i < 6 && j < 6) {
        blocks.set(i, j, top(i, j));
      }
      if (i >= 6 && j >= 6) {
        blocks.set(i, j, bottom(i - 6, j - 6));
      }
    }
  }
  EXPECT(characteristic_polynomial(blocks) == characteristic_polynomial(top) * characteristic_polynomial(bottom));
}

TEST(matrix_charpoly_rational)
{
  algebraical::splitmix64 rng {53};
  for (const std::size_t n : {std::size_t {0}, std::size_t {1}, std::size_t {4}, std::size_t {13}}) {
    std::vector<rational> entries;
    for (std::size_t t {0}; t < n * n; ++t) {
      entries.emplace_back(static_cast<std::int64_t>(below(rng, 201)) - 100, static_cast<std::int64_t>(1 + below(rng, 12)));
    }
    const matrix<rational> a {n, n, std::move(entries), {}};
    EXPECT(characteristic_polynomial(a) == algebraical::detail::berkowitz(a, nullptr));
  }
  EXPECT(characteristic_polynomial(matrix<rational> {{rational {1, 2}, 1}, {1, rational {1, 3}}}) ==
         (polynomial<rational> {rational {-5, 6}, rational {-5, 6}, 1}));
  EXPECT_THROWS(static_cast<void>(characteristic_polynomial(matrix<rational>(2, 3))), std::invalid_argument);
}
