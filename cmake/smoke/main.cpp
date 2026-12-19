// Downstream consumer smoke test: built by a separate CMake project that locates AlgebraicAL only through
// `find_package(algebraical CONFIG)` against an installed copy, so that the installed config package, its include path
// and the algebraical::algebraical target work end to end. The same code runs once by the compiler and once by the
// program.
#include <cstdio>
#include <string>

#include <algebraical/algebraical.hpp>

namespace {
  // 2^61 - 1 is prime: by Fermat's little theorem, 3^(p-1) is 1 modulo p.
  constexpr bool mersenne_61_passes_fermat()
  {
    const algebraical::integer p {(algebraical::integer {1} << 61) - 1};
    return algebraical::pow_mod(3, p - 1, p) == 1;
  }

  static_assert(mersenne_61_passes_fermat());
} // namespace

int main()
{
  const std::string digits {algebraical::factorial(25).to_string()};
  std::printf("25! = %s\n", digits.c_str());
  return mersenne_61_passes_fermat() && digits == "15511210043330985984000000" ? 0 : 1;
}
