// algebraical::real enclosures benchmarked, collected by <sciforge/bench.hpp> and written as one sciforge.bench run
// (JSON) on standard output: the four operations and the square root of intervals of two doubles, against balls of
// 64 and 128 bits. Each sample runs one operation over 4096 pairs of operands (the time per operation is the sample
// divided by 4096); operands are deterministic (algebraical::splitmix64 seeds), so runs compare.
//
//   bench_real [samples]      default 10 samples per case
#include <algebraical/core/random.hpp>
#include <algebraical/real/interval.hpp>
#include <algebraical/real/real.hpp>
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
  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::interval;
  using fields = std::vector<std::pair<std::string, std::string>>;

  constexpr std::size_t operands {4096};

  //! \brief A double in [1, 2) from the stream.
  double unit(algebraical::splitmix64& random)
  {
    return 1.0 + (static_cast<double>(random.next() >> 11U) * 0x1p-53);
  }

  //! \brief `operands` narrow intervals around values in [1, 2).
  std::vector<interval> intervals(std::uint64_t seed)
  {
    algebraical::splitmix64 random {seed};
    std::vector<interval>   out;
    for (std::size_t k {0}; k < operands; ++k) {
      const double x {unit(random)};
      out.emplace_back(x, x * (1.0 + 0x1p-40));
    }
    return out;
  }

  //! \brief `operands` balls of `precision` bits around values in [1, 2), radius 2^−40.
  std::vector<ball> balls(std::uint64_t seed,
                          std::size_t   precision)
  {
    algebraical::splitmix64 random {seed};
    std::vector<ball>       out;
    for (std::size_t k {0}; k < operands; ++k) {
      out.emplace_back(bigfloat {unit(random), precision}, bigfloat {0x1p-40});
    }
    return out;
  }

  //! \brief One operation over every pair: the sum of the lower bounds, so that none is optimised away.
  template <class F>
  double over_intervals(const std::vector<interval>& x,
                        const std::vector<interval>& y,
                        F                            f)
  {
    double sum {0};
    for (std::size_t k {0}; k < operands; ++k) {
      sum += f(x[k], y[k]).lower();
    }
    return sum;
  }

  //! \brief One operation over every pair of balls: how many are finite.
  template <class F>
  std::size_t over_balls(const std::vector<ball>& x,
                         const std::vector<ball>& y,
                         F                        f)
  {
    std::size_t finite {0};
    for (std::size_t k {0}; k < operands; ++k) {
      finite += f(x[k], y[k]).is_finite() ? 1U : 0U;
    }
    return finite;
  }
} // namespace

int main(int    argc,
         char** argv)
{
  const int                samples {argc > 1 ? std::atoi(argv[1]) : 10};
  const fields             size    {{"operations", bench::json_integer(operands)}};
  std::vector<std::string> cases;
  const auto               x       {intervals(1)};
  const auto               y       {intervals(2)};
  cases.push_back(bench::emit_case("interval_add", "s", bench::collect([&] {
                                                                         return over_intervals(x, y, [](const interval& a, const interval& b) { return a + b; });
                                                                       }, samples), size));
  cases.push_back(bench::emit_case("interval_mul", "s", bench::collect([&] {
                                                                         return over_intervals(x, y, [](const interval& a, const interval& b) { return a * b; });
                                                                       }, samples), size));
  cases.push_back(bench::emit_case("interval_div", "s", bench::collect([&] {
                                                                         return over_intervals(x, y, [](const interval& a, const interval& b) { return a / b; });
                                                                       }, samples), size));
  cases.push_back(bench::emit_case("interval_sqrt", "s", bench::collect([&] {
                                                                          return over_intervals(x, y, [](const interval& a, const interval&) { return sqrt(a); });
                                                                        }, samples), size));
  for (const std::size_t precision : {64U, 128U}) {
    const auto        u    {balls(1, precision)};
    const auto        v    {balls(2, precision)};
    const std::string bits {std::to_string(precision)};
    cases.push_back(bench::emit_case("ball" + bits + "_add", "s", bench::collect([&] {
                                                                                   return over_balls(u, v, [precision](const ball& a, const ball& b) {
                                                                                                       return add(a, b, precision);
                                                                                                     });
                                                                                 }, samples), size));
    cases.push_back(bench::emit_case("ball" + bits + "_mul", "s", bench::collect([&] {
                                                                                   return over_balls(u, v, [precision](const ball& a, const ball& b) {
                                                                                                       return mul(a, b, precision);
                                                                                                     });
                                                                                 }, samples), size));
    cases.push_back(bench::emit_case("ball" + bits + "_div", "s", bench::collect([&] {
                                                                                   return over_balls(u, v, [precision](const ball& a, const ball& b) {
                                                                                                       return div(a, b, precision);
                                                                                                     });
                                                                                 }, samples), size));
    cases.push_back(bench::emit_case("ball" + bits + "_sqrt", "s", bench::collect([&] {
                                                                                    return over_balls(u, v, [precision](const ball& a, const ball&) {
                                                                                                        return sqrt(a, precision);
                                                                                                      });
                                                                                  }, samples), size));
  }
  const std::string meta {
    bench::json_object({{"library", bench::json_string("algebraical")}, {"layer", bench::json_string("real")}})};
  const std::string run  {bench::emit_run(meta, cases)};
  std::fwrite(run.data(), 1, run.size(), stdout);
  std::fputc('\n', stdout);
  return 0;
}
