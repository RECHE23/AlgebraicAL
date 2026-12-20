// The integer layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/integer.py to compare with CPython's int.
//
// Operands and results are integers in base 16, with a leading `-` when negative; the fields of an answer are
// separated by blanks. An exception thrown by the library prints `error:` and its type (`domain`, `range`, `argument`,
// `length`); a line that does not parse prints `parse-error`.
//
//   add a b | sub a b | mul a b | sqr a           a + b | a - b | a · b | a · a (one object, the squaring path)
//   div a b                                       the truncated quotient and remainder, then the floor, ceiling and
//                                                 euclidean ones: eight fields
//   shl a k | shr a k                             a · 2^k | ⌊a / 2^k⌋, k a decimal count
//   and a b | or a b | xor a b | not a            the two's complement operations
//   bits a                                        bit_length popcount trailing_zeros, decimal
//   gcd a b | lcm a b | gcdext a b                gcd | lcm | g s t
//   hgcd a b top base                             gcd by half-GCD down to `top` limbs, base case below `base`
//   hgcdext a b top base                          as hgcd, `gcd s` with Euclid's coefficient s of |a|
//   fft a b k inner                               |a · b| by Schönhage–Strassen, transforms of 2^k (0: by size),
//                                                 pointwise products recursing from `inner` limbs
//   inverse a m                                   the inverse in [0, m), or `none`
//   powmod a e m | pow a e                        a^e mod m | a^e, e decimal for pow
//   isqrt a | iroot a k                           ⌊√a⌋ and the remainder | the k-th root truncated toward zero
//   square a                                      1 when a is a perfect square, else 0
//   radix a base                                  a written in the base (2 to 36), read back, and written in base 16
//   double a                                      the nearest double, as C's "%a"
//   fact n | binom n k                            n! | C(n, k), n and k decimal
#include <array>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iostream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <algebraical/integer/integer.hpp>

namespace {
  using algebraical::integer;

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

  std::uint64_t count(const std::string& text)
  {
    std::uint64_t value  {0};
    const auto    result {std::from_chars(text.data(), text.data() + text.size(), value)};
    if (result.ec != std::errc {} || result.ptr != text.data() + text.size()) {
      throw std::invalid_argument {"not a count"};
    }
    return value;
  }

  std::string hex(const integer& x)
  {
    return x.to_string(16);
  }

  std::string answer(const std::vector<std::string>& f)
  {
    const std::string& op {f.at(0)};
    const auto         arg {[&f](std::size_t k) { return integer {f.at(k), 16}; }};
    if (op == "add") {
      return hex(arg(1) + arg(2));
    }
    if (op == "sub") {
      return hex(arg(1) - arg(2));
    }
    if (op == "mul") {
      return hex(arg(1) * arg(2));
    }
    if (op == "fft") {
      const integer a {abs(arg(1))};
      const integer b {abs(arg(2))};
      if (a.is_zero() || b.is_zero()) {
        return hex(integer {});
      }
      std::vector<algebraical::limb>                 product(a.limbs().size() + b.limbs().size(), 0);
      const algebraical::natural::detail::fft_config config {.inner_threshold = static_cast<std::size_t>(count(f.at(4))),
                                                             .max_log         = static_cast<unsigned>(count(f.at(3)))};
      algebraical::natural::detail::mul_fft(product, a.limbs(), b.limbs(), config);
      return hex(integer::from_limbs(product));
    }
    if (op == "sqr") {
      const integer a {arg(1)};
      return hex(a * a);
    }
    if (op == "div") {
      const integer a {arg(1)};
      const integer b {arg(2)};
      std::string   out;
      for (const algebraical::rounding mode : {algebraical::rounding::toward_zero, algebraical::rounding::floor,
                                               algebraical::rounding::ceiling, algebraical::rounding::euclidean}) {
        const algebraical::quotient_remainder qr {algebraical::div_rem(a, b, mode)};
        out += hex(qr.quotient) + " " + hex(qr.remainder) + " ";
      }
      out.pop_back();
      return out;
    }
    if (op == "shl") {
      return hex(arg(1) << count(f.at(2)));
    }
    if (op == "shr") {
      return hex(arg(1) >> count(f.at(2)));
    }
    if (op == "and") {
      return hex(arg(1) & arg(2));
    }
    if (op == "or") {
      return hex(arg(1) | arg(2));
    }
    if (op == "xor") {
      return hex(arg(1) ^ arg(2));
    }
    if (op == "not") {
      return hex(~arg(1));
    }
    if (op == "bits") {
      const integer a {arg(1)};
      return std::to_string(a.bit_length()) + " " + std::to_string(a.popcount()) + " "
             + std::to_string(a.trailing_zeros());
    }
    if (op == "gcd") {
      return hex(algebraical::gcd(arg(1), arg(2)));
    }
    if (op == "hgcd") {
      return hex(algebraical::detail::subquadratic_gcd(abs(arg(1)), abs(arg(2)), static_cast<std::size_t>(count(f.at(3))),
                                                       static_cast<std::size_t>(count(f.at(4)))));
    }
    if (op == "hgcdext") {
      const auto [g, s] {algebraical::detail::subquadratic_gcdext(abs(arg(1)), abs(arg(2)),
                                                                  static_cast<std::size_t>(count(f.at(3))),
                                                                  static_cast<std::size_t>(count(f.at(4))))};
      return hex(g) + " " + hex(s);
    }
    if (op == "lcm") {
      return hex(algebraical::lcm(arg(1), arg(2)));
    }
    if (op == "gcdext") {
      const algebraical::bezout e {algebraical::gcdext(arg(1), arg(2))};
      return hex(e.gcd) + " " + hex(e.s) + " " + hex(e.t);
    }
    if (op == "inverse") {
      const std::optional<integer> x {algebraical::mod_inverse(arg(1), arg(2))};
      return x ? hex(*x) : std::string {"none"};
    }
    if (op == "powmod") {
      return hex(algebraical::pow_mod(arg(1), arg(2), arg(3)));
    }
    if (op == "pow") {
      return hex(algebraical::pow(arg(1), count(f.at(2))));
    }
    if (op == "isqrt") {
      const algebraical::root_remainder r {algebraical::isqrt_rem(arg(1))};
      return hex(r.root) + " " + hex(r.remainder);
    }
    if (op == "iroot") {
      return hex(algebraical::iroot(arg(1), count(f.at(2))));
    }
    if (op == "square") {
      return algebraical::is_perfect_square(arg(1)) ? "1" : "0";
    }
    if (op == "radix") {
      const integer     a    {arg(1)};
      const auto        base {static_cast<unsigned>(count(f.at(2)))};
      const std::string text {a.to_string(base)};
      return text + " " + hex(integer {text, base});
    }
    if (op == "double") {
      std::array<char, 64> buffer {};
      (void)std::snprintf(buffer.data(), buffer.size(), "%a", arg(1).to_double());
      return std::string {buffer.data()};
    }
    if (op == "fact") {
      return hex(algebraical::factorial(count(f.at(1))));
    }
    if (op == "binom") {
      return hex(algebraical::binomial(count(f.at(1)), count(f.at(2))));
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
    } catch (const std::out_of_range&) {
      std::cout << "error: range\n";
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
