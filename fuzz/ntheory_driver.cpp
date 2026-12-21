// The number-theory layer's fuzz driver: reads one operation per line on standard input and writes one answer line
// per operation on standard output, for fuzz/ntheory.py to compare with SymPy.
//
// Integers are written in base 10; the fields of an answer are separated by blanks. An exception thrown by the
// library prints `error:` and its type (`domain`, `length`); a line that does not parse prints `parse-error`.
//
//   isprime n                                     1 or 0
//   next n | prev n                               the smallest prime above n | the largest below
//   jacobi a n | kronecker a n                    the symbol
//   factor n                                      p1 e1 p2 e2 …, ascending (nothing for 1)
//   power n                                       base exponent, the exponent largest
//   totient n | moebius n                         φ(n) | μ(n)
//   divisors n                                    the divisors, ascending
//   sqrtmod a p                                   the smaller square root of a modulo the prime p, or `none`
//   zsqrt a n                                     a square root of a modulo any n, in [0, n/2], or `none`
//   crt r1 m1 r2 m2 …                             the combined residue and modulus, or `none`
//   sieve n                                       the count and the sum of the primes up to n
//   order a n | isroot a n                        the multiplicative order | 1 or 0, a primitive root
//   root n                                        the least primitive root, or `none`
//   log a b n                                     the least x with b^x ≡ a (mod n), or `none`
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/field/field.hpp>
#include <algebraical/ntheory/ntheory.hpp>

namespace {
  using algebraical::integer;
  namespace nt = algebraical::ntheory;

  // The fields of a line, split at blanks.
  std::vector<std::string> split(const std::string& line)
  {
    std::istringstream       in {line};
    std::vector<std::string> fields;
    std::string              field;
    while (in >> field) {
      fields.push_back(field);
    }
    return fields;
  }

  std::string answer(const std::vector<std::string>& f)
  {
    const std::string& op {f.at(0)};
    if (op == "crt") {
      std::vector<nt::congruence> system;
      for (std::size_t k {1}; k + 1 < f.size(); k += 2) {
        system.push_back({integer {f.at(k)}, integer {f.at(k + 1)}});
      }
      const std::optional<nt::congruence> out {nt::crt(system)};
      return out ? out->residue.to_string() + " " + out->modulus.to_string() : "none";
    }
    if (op == "sieve") {
      const std::vector<std::uint64_t> primes {nt::primes_up_to(integer {f.at(1)}.to<std::uint64_t>())};
      integer                          sum;
      for (const std::uint64_t p : primes) {
        sum += p;
      }
      return std::to_string(primes.size()) + " " + sum.to_string();
    }
    const integer n {f.at(1)};
    if (op == "isprime") {
      return nt::is_prime(n) ? "1" : "0";
    }
    if (op == "next") {
      return nt::next_prime(n).to_string();
    }
    if (op == "prev") {
      return nt::prev_prime(n).to_string();
    }
    if (op == "factor") {
      std::string out;
      for (const nt::prime_power& item : nt::factor(n)) {
        out += item.prime.to_string() + " " + std::to_string(item.exponent) + " ";
      }
      return out.empty() ? "1" : out.substr(0, out.size() - 1);
    }
    if (op == "power") {
      const nt::integer_power power {nt::perfect_power(n)};
      return power.base.to_string() + " " + std::to_string(power.exponent);
    }
    if (op == "root") {
      const std::optional<integer> root {nt::primitive_root(n)};
      return root ? root->to_string() : "none";
    }
    if (op == "totient") {
      return nt::totient(n).to_string();
    }
    if (op == "moebius") {
      return std::to_string(nt::moebius(n));
    }
    if (op == "divisors") {
      std::string out;
      for (const integer& d : nt::divisors(n)) {
        out += d.to_string() + " ";
      }
      return out.substr(0, out.size() - 1);
    }
    const integer m {f.at(2)};
    if (op == "jacobi") {
      return std::to_string(nt::jacobi(n, m));
    }
    if (op == "kronecker") {
      return std::to_string(nt::kronecker(n, m));
    }
    if (op == "order") {
      return nt::multiplicative_order(n, m).to_string();
    }
    if (op == "isroot") {
      return nt::is_primitive_root(n, m) ? "1" : "0";
    }
    if (op == "log") {
      const std::optional<integer> log {nt::discrete_log(n, m, integer {f.at(3)})};
      return log ? log->to_string() : "none";
    }
    if (op == "zsqrt") {
      const std::optional<algebraical::zmod> root {sqrt(algebraical::zmod {n, m})};
      return root ? root->value().to_string() : "none";
    }
    if (op == "sqrtmod") {
      const std::optional<integer> root {nt::sqrt_mod(n, m)};
      return root ? root->to_string() : "none";
    }
    throw std::invalid_argument {"unknown operation"};
  }
} // namespace

int main()
{
  std::ios::sync_with_stdio(false);
  std::string line;
  while (std::getline(std::cin, line)) {
    const std::vector<std::string> fields {split(line)};
    if (fields.empty()) {
      continue;
    }
    try {
      std::cout << answer(fields) << '\n';
    } catch (const std::domain_error&) {
      std::cout << "error: domain\n";
    } catch (const std::length_error&) {
      std::cout << "error: length\n";
    } catch (const std::invalid_argument&) {
      std::cout << "parse-error\n";
    } catch (const std::exception&) {
      std::cout << "error: other\n";
    }
  }
  return 0;
}
