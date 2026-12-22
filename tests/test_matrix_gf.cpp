// Matrices over gf<P> against the same matrices over zmod modulo P (P = 2^61 − 1): products, determinants, ranks,
// reduced echelon forms, kernels, inverses, systems and characteristic polynomials; text; singular matrices.
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/core/random.hpp>
#include <algebraical/field/field.hpp>
#include <algebraical/matrix/matrix.hpp>
#include <sciforge/test/framework.hpp>

namespace {
  using algebraical::gf;
  using algebraical::integer;
  using algebraical::matrix;
  using algebraical::zmod;

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};
  using F       = gf<m61>;
  using fmatrix = matrix<F>;
  using zmatrix = matrix<zmod>;

  // The same matrix over both rings.
  bool same(const fmatrix& f,
            const zmatrix& z)
  {
    return f.to_string() == z.to_string();
  }
} // namespace

TEST(matrix_gf_against_zmod)
{
  algebraical::splitmix64 rng {13};
  const integer           p   {m61};
  for (std::size_t n {1}; n < 9; ++n) {
    for (int singular {0}; singular < 2; ++singular) {
      std::vector<integer> v;
      for (std::size_t i {0}; i < n * n; ++i) {
        v.emplace_back(rng.below(singular != 0 ? 3 : m61));
      }
      if (singular != 0) { // the last row the sum of the others
        for (std::size_t j {0}; j < n; ++j) {
          integer sum {};
          for (std::size_t i {0}; i + 1 < n; ++i) {
            sum += v[(i * n) + j];
          }
          v[((n - 1) * n) + j] = sum;
        }
      }
      const fmatrix f {fmatrix::from_integers(n, n, v, {})};
      const zmatrix z {zmatrix::from_integers(n, n, v, p)};
      EXPECT(same(f * f, z * z) && same(f + f, z + z));
      EXPECT_EQ(determinant(f).value(), determinant(z).value());
      EXPECT_EQ(rank(f), rank(z));
      EXPECT(same(rref(f).reduced, rref(z).reduced));
      EXPECT(same(kernel(f), kernel(z)));
      EXPECT_EQ(characteristic_polynomial(f).to_string(), characteristic_polynomial(z).to_string());
      if (determinant(f).is_zero()) {
        EXPECT_THROWS(static_cast<void>(inverse(f)), std::domain_error);
      }
      else {
        EXPECT(same(inverse(f), inverse(z)));
        const fmatrix b {fmatrix::from_integers(n, 1, std::vector<integer>(n, integer {1}), {})};
        EXPECT(f * solve(f, b) == b);
      }
    }
  }
  EXPECT_EQ((fmatrix {{1, 2}, {3, 4}}).to_string(), std::string {"[[1, 2], [3, 4]] (mod 2305843009213693951)"});
  EXPECT_EQ(determinant(fmatrix {{1, 2}, {3, 4}}), F {-2});
  static_assert(determinant(fmatrix {{1, 2}, {3, 4}}) == F {-2});
}
