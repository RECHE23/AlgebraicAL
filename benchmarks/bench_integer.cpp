// algebraical::integer benchmarks, collected by <sciforge/bench.hpp> and written as one sciforge.bench run (JSON) on
// standard output: products and squares from 1 to 4096 limbs (schoolbook, then Karatsuba), the division of 2n limbs
// by n, Lehmer's GCD, the conversion to and from decimal text, and 10000!. Operands are deterministic
// (algebraical::splitmix64 seeds), so runs compare.
//
//   bench_integer [samples]      default 10 samples per case
#include <algebraical/core/random.hpp>
#include <algebraical/integer/integer.hpp>
#include <sciforge/bench.hpp>

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

namespace {
  namespace bench = sciforge::bench;
  using algebraical::integer;
  using fields = std::vector<std::pair<std::string, std::string>>;

  //! \brief A random positive integer of exactly `limbs` limbs.
  integer random_integer(std::size_t   limbs,
                         std::uint64_t seed)
  {
    algebraical::splitmix64        random {seed};
    std::vector<algebraical::limb> magnitude(limbs);
    for (algebraical::limb& x : magnitude) {
      x = random.next();
    }
    magnitude.back() |= algebraical::limb {1} << 63U;
    return integer::from_limbs(magnitude);
  }
} // namespace

int main(int    argc,
         char** argv)
{
  const int                samples {argc > 1 ? std::atoi(argv[1]) : 10};
  std::vector<std::string> cases;
  for (const std::size_t n : {1U, 4U, 16U, 64U, 256U, 1024U, 4096U}) {
    const integer a    {random_integer(n, n)};
    const integer b    {random_integer(n, n + 1)};
    const fields  size {{"limbs", bench::json_integer(n)}};
    cases.push_back(bench::emit_case("mul_" + std::to_string(n), "s", bench::collect([&] { return a * b; }, samples),
                                     size));
    cases.push_back(bench::emit_case("sqr_" + std::to_string(n), "s", bench::collect([&] { return a * a; }, samples),
                                     size));
    const integer dividend {random_integer(2 * n, n + 2)};
    cases.push_back(bench::emit_case("div_" + std::to_string(2 * n) + "_by_" + std::to_string(n), "s",
                                     bench::collect([&] { return dividend / a; }, samples), size));
    cases.push_back(bench::emit_case("gcd_" + std::to_string(n), "s",
                                     bench::collect([&] { return algebraical::gcd(a, b); }, samples), size));
    if (n <= 1024) {
      const std::string text {a.to_string()};
      cases.push_back(bench::emit_case("to_decimal_" + std::to_string(n), "s",
                                       bench::collect([&] { return a.to_string(); }, samples), size));
      cases.push_back(bench::emit_case("from_decimal_" + std::to_string(n), "s",
                                       bench::collect([&] { return integer {text}; }, samples), size));
    }
  }
  cases.push_back(bench::emit_case("factorial_10000", "s",
                                   bench::collect([] { return algebraical::factorial(10000); }, samples), fields {}));
  const std::string meta {
    bench::json_object({{"library", bench::json_string("algebraical")}, {"layer", bench::json_string("integer")}})};
  const std::string run  {bench::emit_run(meta, cases)};
  std::fwrite(run.data(), 1, run.size(), stdout);
  std::fputc('\n', stdout);
  return 0;
}
