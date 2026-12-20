// The integer layer head to head: algebraical::integer against GMP (mpz), Boost.Multiprecision (cpp_int) and FLINT
// (fmpz), on the same operands, written as one sciforge.bench run (JSON) on standard output. Each competitor is
// compiled in only when CMake finds it (ALGEBRAICAL_COMPETE_GMP, _BOOST, _FLINT); benchmarks/compete/report.py turns
// the run into a table of medians and ratios. Operations: the product and the square of n limbs, the quotient of 2n
// limbs by n, the GCD, the conversion to and from decimal, and 10000!. Operands are deterministic (splitmix64).
//
//   integer_runner [samples]      default 10 samples per case
#include <algebraical/algebraical.hpp>
#include <algebraical/core/random.hpp>
#include <sciforge/bench.hpp>

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#if defined(ALGEBRAICAL_COMPETE_GMP)
#include <gmp.h>
#endif
#if defined(ALGEBRAICAL_COMPETE_BOOST)
#include <boost/multiprecision/cpp_int.hpp>
#endif
#if defined(ALGEBRAICAL_COMPETE_FLINT)
#include <flint/fmpz.h>
#endif

namespace {
  namespace bench = sciforge::bench;
  using algebraical::integer;
  using algebraical::limb;
  using fields      = std::vector<std::pair<std::string, std::string>>;
  using limb_vector = std::vector<limb>;

  constexpr std::size_t sizes[] {1, 4, 16, 64, 256, 1024, 4096, 16384};

  // The GCD (quadratic for every competitor but GMP and FLINT) and Boost (schoolbook products) stop here.
  constexpr std::size_t quadratic_limit {4096};

  //! \brief `n` random limbs, the top one with its top bit set.
  limb_vector random_limbs(std::size_t   n,
                           std::uint64_t seed)
  {
    algebraical::splitmix64 random {seed};
    limb_vector             out(n);
    for (limb& x : out) {
      x = random.next();
    }
    out.back() |= limb {1} << 63U;
    return out;
  }

  //! \brief The operands of size `n`: two factors, and a dividend of twice their size.
  struct operands
  {
    limb_vector a;
    limb_vector b;
    limb_vector dividend;
  };

  operands operands_of(std::size_t n)
  {
    return operands {.a = random_limbs(n, n), .b = random_limbs(n, n + 1), .dividend = random_limbs(2 * n, n + 2)};
  }

  //! \brief Records the samples of one operation of one library.
  void record(std::vector<std::string>&  cases,
              const std::string&         library,
              const std::string&         operation,
              std::size_t                n,
              const std::vector<double>& raw)
  {
    const std::string name {library + "/" + operation + (n == 0 ? std::string {} : "_" + std::to_string(n))};
    cases.push_back(bench::emit_case(name, "s", raw,
                                     fields {{"library", bench::json_string(library)},
                                       {"operation", bench::json_string(operation)},
                                       {"limbs", bench::json_integer(n)}}));
  }

  void run_algebraical(std::vector<std::string>& cases,
                       int                       samples)
  {
    for (const std::size_t n : sizes) {
      const operands    o    {operands_of(n)};
      const integer     a    {integer::from_limbs(o.a)};
      const integer     b    {integer::from_limbs(o.b)};
      const integer     d    {integer::from_limbs(o.dividend)};
      const std::string text {a.to_string()};
      record(cases, "algebraical", "mul", n, bench::collect([&] { return a * b; }, samples));
      record(cases, "algebraical", "sqr", n, bench::collect([&] { return a * a; }, samples));
      record(cases, "algebraical", "div", n, bench::collect([&] { return d / a; }, samples));
      if (n <= quadratic_limit) {
        record(cases, "algebraical", "gcd", n, bench::collect([&] { return algebraical::gcd(a, b); }, samples));
      }
      record(cases, "algebraical", "to_decimal", n, bench::collect([&] { return a.to_string(); }, samples));
      record(cases, "algebraical", "from_decimal", n, bench::collect([&] { return integer {text}; }, samples));
    }
    record(cases, "algebraical", "factorial_10000", 0,
           bench::collect([] { return algebraical::factorial(10000); }, samples));
  }

#if defined(ALGEBRAICAL_COMPETE_GMP)
  //! \brief An mpz_t holding the limbs.
  struct gmp_integer
  {
    mpz_t value;

    gmp_integer()
    {
      mpz_init(value);
    }

    explicit gmp_integer(const limb_vector& limbs)
      : gmp_integer {}
    {
      mpz_import(value, limbs.size(), -1, sizeof(limb), 0, 0, limbs.data());
    }

    gmp_integer(const gmp_integer&)            = delete;
    gmp_integer& operator=(const gmp_integer&) = delete;

    ~gmp_integer()
    {
      mpz_clear(value);
    }
  };

  void run_gmp(std::vector<std::string>& cases,
               int                       samples)
  {
    for (const std::size_t n : sizes) {
      const operands    o {operands_of(n)};
      const gmp_integer a {o.a};
      const gmp_integer b {o.b};
      const gmp_integer d {o.dividend};
      gmp_integer       r;
      std::string       buffer(mpz_sizeinbase(a.value, 10) + 2, '\0');
      mpz_get_str(buffer.data(), 10, a.value);
      const std::string text {buffer.c_str()};
      record(cases, "gmp", "mul", n, bench::collect([&] {
                                                      mpz_mul(r.value, a.value, b.value);
                                                      return mpz_size(r.value);
                                                    }, samples));
      record(cases, "gmp", "sqr", n, bench::collect([&] {
                                                      mpz_mul(r.value, a.value, a.value);
                                                      return mpz_size(r.value);
                                                    }, samples));
      record(cases, "gmp", "div", n, bench::collect([&] {
                                                      mpz_tdiv_q(r.value, d.value, a.value);
                                                      return mpz_size(r.value);
                                                    }, samples));
      if (n <= quadratic_limit) {
        record(cases, "gmp", "gcd", n, bench::collect([&] {
                                                        mpz_gcd(r.value, a.value, b.value);
                                                        return mpz_size(r.value);
                                                      }, samples));
      }
      record(cases, "gmp", "to_decimal", n, bench::collect([&] {
                                                             std::string out(mpz_sizeinbase(a.value, 10) + 2, '\0');
                                                             mpz_get_str(out.data(), 10, a.value);
                                                             return out.size();
                                                           }, samples));
      record(cases, "gmp", "from_decimal", n, bench::collect([&] {
                                                               mpz_set_str(r.value, text.c_str(), 10);
                                                               return mpz_size(r.value);
                                                             }, samples));
    }
    gmp_integer r;
    record(cases, "gmp", "factorial_10000", 0, bench::collect([&] {
                                                                mpz_fac_ui(r.value, 10000);
                                                                return mpz_size(r.value);
                                                              }, samples));
  }

#endif

#if defined(ALGEBRAICAL_COMPETE_BOOST)
  void run_boost(std::vector<std::string>& cases,
                 int                       samples)
  {
    using boost::multiprecision::cpp_int;
    for (const std::size_t n : sizes) {
      if (n > quadratic_limit) {
        break;
      }
      const operands o {operands_of(n)};
      cpp_int        a;
      cpp_int        b;
      cpp_int        d;
      import_bits(a, o.a.begin(), o.a.end(), 64, false);
      import_bits(b, o.b.begin(), o.b.end(), 64, false);
      import_bits(d, o.dividend.begin(), o.dividend.end(), 64, false);
      const std::string text {a.str()};
      record(cases, "boost", "mul", n, bench::collect([&] { return cpp_int {a * b}; }, samples));
      record(cases, "boost", "sqr", n, bench::collect([&] { return cpp_int {a * a}; }, samples));
      record(cases, "boost", "div", n, bench::collect([&] { return cpp_int {d / a}; }, samples));
      record(cases, "boost", "gcd", n, bench::collect([&] { return cpp_int {gcd(a, b)}; }, samples));
      record(cases, "boost", "to_decimal", n, bench::collect([&] { return a.str(); }, samples));
      record(cases, "boost", "from_decimal", n, bench::collect([&] { return cpp_int {text}; }, samples));
    }
  }

#endif

#if defined(ALGEBRAICAL_COMPETE_FLINT)
  //! \brief An fmpz_t holding the limbs (through GMP's import).
  struct flint_integer
  {
    fmpz_t value;

    flint_integer()
    {
      fmpz_init(value);
    }

    explicit flint_integer(const limb_vector& limbs)
      : flint_integer {}
    {
      const gmp_integer g {limbs};
      fmpz_set_mpz(value, g.value);
    }

    flint_integer(const flint_integer&)            = delete;
    flint_integer& operator=(const flint_integer&) = delete;

    ~flint_integer()
    {
      fmpz_clear(value);
    }
  };

  void run_flint(std::vector<std::string>& cases,
                 int                       samples)
  {
    for (const std::size_t n : sizes) {
      const operands      o {operands_of(n)};
      const flint_integer a {o.a};
      const flint_integer b {o.b};
      const flint_integer d {o.dividend};
      flint_integer       r;
      std::string         buffer(fmpz_sizeinbase(a.value, 10) + 2, '\0');
      fmpz_get_str(buffer.data(), 10, a.value);
      const std::string text {buffer.c_str()};
      record(cases, "flint", "mul", n, bench::collect([&] {
                                                        fmpz_mul(r.value, a.value, b.value);
                                                        return fmpz_size(r.value);
                                                      }, samples));
      record(cases, "flint", "sqr", n, bench::collect([&] {
                                                        fmpz_mul(r.value, a.value, a.value);
                                                        return fmpz_size(r.value);
                                                      }, samples));
      record(cases, "flint", "div", n, bench::collect([&] {
                                                        fmpz_tdiv_q(r.value, d.value, a.value);
                                                        return fmpz_size(r.value);
                                                      }, samples));
      if (n <= quadratic_limit) {
        record(cases, "flint", "gcd", n, bench::collect([&] {
                                                          fmpz_gcd(r.value, a.value, b.value);
                                                          return fmpz_size(r.value);
                                                        }, samples));
      }
      record(cases, "flint", "to_decimal", n, bench::collect([&] {
                                                               std::string out(fmpz_sizeinbase(a.value, 10) + 2, '\0');
                                                               fmpz_get_str(out.data(), 10, a.value);
                                                               return out.size();
                                                             }, samples));
      record(cases, "flint", "from_decimal", n, bench::collect([&] {
                                                                 fmpz_set_str(r.value, text.c_str(), 10);
                                                                 return fmpz_size(r.value);
                                                               }, samples));
    }
    flint_integer r;
    record(cases, "flint", "factorial_10000", 0, bench::collect([&] {
                                                                  fmpz_fac_ui(r.value, 10000);
                                                                  return fmpz_size(r.value);
                                                                }, samples));
  }

#endif
} // namespace

int main(int    argc,
         char** argv)
{
  const int                samples   {argc > 1 ? std::atoi(argv[1]) : 10};
  std::vector<std::string> cases;
  std::string              libraries {"algebraical"};
  run_algebraical(cases, samples);
#if defined(ALGEBRAICAL_COMPETE_GMP)
  run_gmp(cases, samples);
  libraries += std::string {" gmp-"} + gmp_version;
#endif
#if defined(ALGEBRAICAL_COMPETE_BOOST)
  run_boost(cases, samples);
  libraries += " boost-" + std::to_string(BOOST_VERSION);
#endif
#if defined(ALGEBRAICAL_COMPETE_FLINT)
  run_flint(cases, samples);
  libraries += std::string {" flint-"} + FLINT_VERSION;
#endif
  const std::string meta {bench::json_object({{"library", bench::json_string("algebraical")},
                                               {"layer", bench::json_string("integer")},
                                               {"competitors", bench::json_string(libraries)}})};
  const std::string run {bench::emit_run(meta, cases)};
  std::fwrite(run.data(), 1, run.size(), stdout);
  std::fputc('\n', stdout);
  return 0;
}
