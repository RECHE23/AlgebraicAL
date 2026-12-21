// The characteristic polynomial by Berkowitz's algorithm: monic of degree n, its next coefficient −trace and its
// constant (−1)^n · det, Cayley and Hamilton's theorem (p(A) = 0), invariance under unimodular similarity, its images
// over Q and modulo primes and composites (the algorithm divides nowhere), known values, and a non-square matrix.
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
