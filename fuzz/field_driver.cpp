// The field layer's fuzz driver: reads one operation per line on standard input and writes one answer line per
// operation on standard output, for fuzz/field.py to compare with a reference written there.
//
// The first field names the field, one of those built below; an element is its coefficients in base 10, constant
// first, separated by commas (one for GF(p)). An exception thrown by the library prints `error:` and its kind
// (`zero` for a division by zero, `domain`, `argument`); a line that does not parse prints `parse-error`.
//
//   F modulus                                     the modulus below its leading 1 (empty for GF(p))
//   F add x y | sub x y | mul x y | div x y       x + y | x − y | x · y | x / y
//   F neg x | inv x                               −x | 1/x
//   F pow x e                                     x^e, e a signed decimal integer
//   F frob x | trace x | norm x                   x^p | the trace into GF(p) | the norm into GF(p) (GF(p^k) alone)
//   F int n                                       the element of the integer n, any sign
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <algebraical/core/error.hpp>
#include <algebraical/field/extension.hpp>
#include <algebraical/field/gf.hpp>

namespace {
  using algebraical::integer;

  constexpr std::uint64_t m61 {(std::uint64_t {1} << 61U) - 1};
  constexpr std::uint64_t p64 {0xFFFFFFFFFFFFFFC5ULL}; // 2^64 − 59

  std::vector<std::string> split(const std::string& line,
                                 char               separator)
  {
    std::vector<std::string> fields;
    std::string              field;
    std::istringstream       in {line};
    while (std::getline(in, field, separator)) {
      if (!field.empty()) {
        fields.push_back(field);
      }
    }
    return fields;
  }

  std::vector<integer> coefficients_of(const std::string& text)
  {
    std::vector<integer> out;
    for (const std::string& c : split(text, ',')) {
      out.emplace_back(c);
    }
    return out;
  }

  template <class T>
  std::string joined(const T& words)
  {
    std::string out;
    for (const auto& w : words) {
      out += (out.empty() ? "" : ",") + std::to_string(w);
    }
    return out;
  }

  // GF(p): one coefficient.
  template <std::uint64_t P>
  struct prime_field
  {
    using element = algebraical::gf<P>;
    static element read(const std::string& text)
    {
      const std::vector<integer> c {coefficients_of(text)};
      if (c.size() != 1) {
        throw std::invalid_argument {"one coefficient"};
      }
      return element {c[0]};
    }

    static std::string write(const element& x)
    {
      return x.value().to_string();
    }

    static std::string modulus()
    {
      return "";
    }
  };

  // GF(p^k): k coefficients at most.
  template <std::uint64_t P, std::size_t K>
  struct extension_field
  {
    using element = algebraical::gfq<P, K>;
    static element read(const std::string& text)
    {
      const std::vector<integer> c {coefficients_of(text)};
      return element::from_coefficients(std::span<const integer> {c});
    }

    static std::string write(const element& x)
    {
      return joined(x.coefficients());
    }

    static std::string modulus()
    {
      return joined(element::modulus());
    }
  };

  template <class Field>
  std::string answer(const std::vector<std::string>& f)
  {
    using element = typename Field::element;
    const std::string& op {f.at(1)};
    if (op == "modulus") {
      return Field::modulus();
    }
    if (op == "int") {
      return Field::write(element {integer {f.at(2)}});
    }
    const element x {Field::read(f.at(2))};
    if (op == "neg") {
      return Field::write(-x);
    }
    if (op == "inv") {
      return Field::write(inverse(x));
    }
    if (op == "pow") {
      return Field::write(pow(x, integer {f.at(3)}));
    }
    if constexpr (requires { frobenius(x); }) {
      if (op == "frob") {
        return Field::write(frobenius(x));
      }
      if (op == "trace") {
        return trace(x).value().to_string();
      }
      if (op == "norm") {
        return norm(x).value().to_string();
      }
    }
    const element y {Field::read(f.at(3))};
    if (op == "add") {
      return Field::write(x + y);
    }
    if (op == "sub") {
      return Field::write(x - y);
    }
    if (op == "mul") {
      return Field::write(x * y);
    }
    if (op == "div") {
      return Field::write(x / y);
    }
    throw std::invalid_argument {"unknown operation"};
  }

  std::string dispatch(const std::vector<std::string>& f)
  {
    const std::string& name {f.at(0)};
    if (name == "gf2") {
      return answer<prime_field<2>>(f);
    }
    if (name == "gf65537") {
      return answer<prime_field<65537>>(f);
    }
    if (name == "gfm61") {
      return answer<prime_field<m61>>(f);
    }
    if (name == "gfp64") {
      return answer<prime_field<p64>>(f);
    }
    if (name == "gfq2_8") {
      return answer<extension_field<2, 8>>(f);
    }
    if (name == "gfq3_5") {
      return answer<extension_field<3, 5>>(f);
    }
    if (name == "gfq7_3") {
      return answer<extension_field<7, 3>>(f);
    }
    if (name == "gfq65537_2") {
      return answer<extension_field<65537, 2>>(f);
    }
    if (name == "gfqm61_2") {
      return answer<extension_field<m61, 2>>(f);
    }
    if (name == "gfqp64_2") {
      return answer<extension_field<p64, 2>>(f);
    }
    throw std::invalid_argument {"unknown field"};
  }
} // namespace

int main()
{
  std::ios::sync_with_stdio(false);
  std::string line;
  while (std::getline(std::cin, line)) {
    const std::vector<std::string> fields {split(line, ' ')};
    if (fields.empty()) {
      continue;
    }
    try {
      std::cout << dispatch(fields) << '\n';
    } catch (const algebraical::division_by_zero&) {
      std::cout << "error: zero\n";
    } catch (const std::domain_error&) {
      std::cout << "error: domain\n";
    } catch (const std::invalid_argument&) {
      std::cout << "error: argument\n";
    } catch (const std::exception&) {
      std::cout << "error: other\n";
    }
  }
  return 0;
}
