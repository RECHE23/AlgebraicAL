// AlgebraicAL: the Python extension module (CPython Limited API, abi3), algebraical._algebraical. Python's int crosses
// into algebraical::integer and back (through a machine word when it fits, through its hexadecimal digits otherwise,
// linear in its size both ways), and a Fraction as its numerator and denominator. The package's pure-Python modules
// (algebraical.integer, algebraical.rational, algebraical.ntheory) are the public surface; this module is their
// engine.
#define PY_SSIZE_T_CLEAN
// Py_LIMITED_API (0x030B0000, abi3) comes from setup.py, which leaves it out for a free-threaded CPython: its headers
// refuse the limited API, and that build is a wheel of its own.
#include <Python.h>

#include <sciforge/binding/convert.hpp>
#include <sciforge/binding/dispatch.hpp>
#include <sciforge/binding/error.hpp>
#include <sciforge/binding/gil.hpp>
#include <sciforge/binding/module.hpp>

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <algebraical/algebraical.hpp>

#if defined(Py_GIL_DISABLED) && !defined(SCIFORGE_BINDING_NO_GIL)
#error "a free-threaded build needs SciForge 2026.10.7 or later (sciforge-build>=2026.10.7)"
#endif

// setup.py defines ALGEBRAICAL_VERSION from pyproject.toml, as a bare preprocessing number.
#ifndef ALGEBRAICAL_VERSION
#error "ALGEBRAICAL_VERSION must be defined by the build (setup.py reads it from pyproject.toml)"
#endif
#define ALGEBRAICAL_BINDING_STRING(x) #x
#define ALGEBRAICAL_BINDING_EXPAND(x) ALGEBRAICAL_BINDING_STRING(x)

SCIFORGE_BINDING_ERROR_GETTER;

namespace {

  // ------------------------------------------------------------------------------------------------------------------
  // Python objects: an owned reference until handed over (or released at the end of its scope).
  // ------------------------------------------------------------------------------------------------------------------

  class owned
  {
  public:

    explicit owned(PyObject* object)
      : object_ {object}
    {
      if (object_ == nullptr) {
        throw sciforge::binding::error_already_set {};
      }
    }

    owned(const owned&)            = delete;
    owned& operator=(const owned&) = delete;
    owned(owned&&)                 = delete;
    owned& operator=(owned&&)      = delete;

    ~owned()
    {
      Py_XDECREF(object_);
    }

    [[nodiscard]] PyObject* get() const noexcept
    {
      return object_;
    }

    [[nodiscard]] PyObject* release() noexcept
    {
      return std::exchange(object_, nullptr);
    }

  private:

    PyObject* object_;
  };
} // namespace

namespace sciforge::binding {

  // Python's int (or any object with __index__) as an algebraical::integer, and back.
  template <>
  struct caster<algebraical::integer>
  {
    static algebraical::integer from_python(PyObject* obj)
    {
      PyObject* const found {PyNumber_Index(obj)}; // new reference to an int
      if (found == nullptr) {
        // Only a TypeError means "not an integer"; anything else __index__ raised (MemoryError, KeyboardInterrupt, a
        // ValueError of its own) stays as it is.
        if (PyErr_ExceptionMatches(PyExc_TypeError) == 0) {
          throw error_already_set {};
        }
        PyErr_Clear();
        throw cast_error {"expected int, got " + py_type_name(obj)};
      }
      const owned     index    {found};
      int             overflow {0};
      const long long small    {PyLong_AsLongLongAndOverflow(index.get(), &overflow)};
      if (overflow == 0 && (small != -1 || PyErr_Occurred() == nullptr)) {
        return algebraical::integer {small};
      }
      PyErr_Clear();
      const owned       text {PyNumber_ToBase(index.get(), 16)}; // "0x…" or "-0x…"
      Py_ssize_t        size {0};
      const char* const data {PyUnicode_AsUTF8AndSize(text.get(), &size)};
      if (data == nullptr) {
        throw error_already_set {};
      }
      std::string_view digits          {data, static_cast<std::size_t>(size)};
      const bool       negative        {digits.front() == '-'};
      digits.remove_prefix(negative ? 3U : 2U);
      const algebraical::integer value {digits, 16};
      return negative ? -value : value;
    }

    static PyObject* to_python(const algebraical::integer& value)
    {
      if (value.fits<long long>()) {
        return PyLong_FromLongLong(value.to<long long>());
      }
      const std::string text {value.to_string(16)};
      return PyLong_FromString(text.c_str(), nullptr, 16);
    }
  };
} // namespace sciforge::binding

namespace {

  namespace sb = sciforge::binding;
  namespace nt = algebraical::ntheory;
  using algebraical::integer;
  using algebraical::rational;

  // ------------------------------------------------------------------------------------------------------------------
  // Errors: no C++ exception crosses the C API. The library's domain_error (a modulus that is not prime, a root of a
  // negative number) and invalid_argument become ValueError, a size past a limit OverflowError, bad_alloc
  // MemoryError, anything else algebraical.error.
  // ------------------------------------------------------------------------------------------------------------------

  void set_python_error()
  {
    try {
      throw;
    }
    catch (const sb::error_already_set&) {
      // The Python error stands.
    }
    catch (const sb::cast_error& refused) {
      PyErr_SetString(PyExc_TypeError, refused.what());
    }
    catch (const std::bad_alloc&) {
      PyErr_NoMemory();
    }
    catch (const std::domain_error& refused) {
      PyErr_SetString(PyExc_ValueError, refused.what());
    }
    catch (const std::invalid_argument& refused) {
      PyErr_SetString(PyExc_ValueError, refused.what());
    }
    catch (const std::length_error& refused) {
      PyErr_SetString(PyExc_OverflowError, refused.what());
    }
    catch (const std::out_of_range& refused) {
      PyErr_SetString(PyExc_OverflowError, refused.what());
    }
    catch (...) {
      sb::set_cpp_error(sciforge_module_error());
    }
  }

  // Runs `body`; a C++ exception becomes its Python error and leaves as error_already_set, which the dispatch passes
  // through.
  template <class F>
  decltype(auto) translated(F && body)
  {
    try {
      return std::forward<F>(body)();
    }
    catch (...) {
      set_python_error();
      throw sb::error_already_set {};
    }
  }

  // Runs `body` without the GIL when `heavy`: it must touch no Python object. Its exception leaves after the GIL is
  // back (the release is undone as the stack unwinds).
  template <class F>
  decltype(auto) computed(bool heavy,
                          F &&  body)
  {
    const sb::scoped_gil_release release {heavy};
    return std::forward<F>(body)();
  }

  // An integer large enough that the work on it outlasts releasing and taking back the GIL.
  bool large(const integer& n)
  {
    constexpr std::size_t bits {256};
    return n.bit_length() > bits;
  }

  PyObject* to_python(const integer& value)
  {
    return sb::caster<integer>::to_python(value);
  }

  // A tuple of the given references, each owned from its creation: one that fails (an exception set, or a C++
  // exception) throws before the next is made, and those made are released.
  template <class ... Items>
  requires (std::same_as<Items, owned> && ...)
  PyObject* tuple_of(Items ... items) // NOLINT(performance-unnecessary-value-param): prvalues, owned is not movable
  {
    owned       out   {PyTuple_New(static_cast<Py_ssize_t>(sizeof...(items)))};
    Py_ssize_t  index {0};
    (PyTuple_SetItem(out.get(), index++, items.release()), ...); // each stolen
    return out.release();
  }

  // A list of `values`, each through `convert` (a new reference or nullptr).
  template <class T, class Convert>
  PyObject* list_of(const std::vector<T>& values,
                    Convert               convert)
  {
    owned out {PyList_New(static_cast<Py_ssize_t>(values.size()))};
    for (std::size_t k {0}; k < values.size(); ++k) {
      PyObject* item {convert(values[k])};
      if (item == nullptr) {
        throw sb::error_already_set {};
      }
      PyList_SetItem(out.get(), static_cast<Py_ssize_t>(k), item); // steals
    }
    return out.release();
  }

  // A Fraction's terms as a rational (they are coprime and the denominator positive, but the constructor checks).
  rational from_terms(const integer& numerator,
                      const integer& denominator)
  {
    return rational {numerator, denominator};
  }

  PyObject* terms_of(const rational& x)
  {
    return tuple_of(owned {to_python(x.numerator())}, owned {to_python(x.denominator())});
  }

  // ------------------------------------------------------------------------------------------------------------------
  // The module's functions.
  // ------------------------------------------------------------------------------------------------------------------

  std::string version()
  {
    return ALGEBRAICAL_BINDING_EXPAND(ALGEBRAICAL_VERSION);
  }

  // Integers.

  integer iroot(const integer& n,
                std::uint64_t  k)
  {
    return translated([&] { return computed(large(n), [&] { return algebraical::iroot(n, k); }); });
  }

  PyObject* isqrt_rem(const integer& n)
  {
    return translated([&] {
                        const algebraical::root_remainder out {computed(large(n), [&] { return algebraical::isqrt_rem(n); })};
                        return tuple_of(owned {to_python(out.root)}, owned {to_python(out.remainder)});
                      });
  }

  bool is_perfect_square(const integer& n)
  {
    return translated([&] { return algebraical::is_perfect_square(n); });
  }

  PyObject* gcdext(const integer& a,
                   const integer& b)
  {
    return translated([&] {
                        const algebraical::bezout out {computed(large(a) || large(b), [&] { return algebraical::gcdext(a, b); })};
                        return tuple_of(owned {to_python(out.gcd)}, owned {to_python(out.s)}, owned {to_python(out.t)});
                      });
  }

  // Rationals, as (numerator, denominator) pairs.

  PyObject* continued_fraction(const integer& numerator,
                               const integer& denominator)
  {
    return translated([&] {
                        const rational             x {from_terms(numerator, denominator)};
                        const std::vector<integer> terms {
                          computed(large(denominator), [&] { return algebraical::continued_fraction(x); })};
                        return list_of(terms, [](const integer& t) { return to_python(t); });
                      });
  }

  PyObject* from_continued_fraction(PyObject* iterable)
  {
    return translated([&] {
                        std::vector<integer> terms;
                        owned                iterator {PyObject_GetIter(iterable)};
                        while (PyObject* item = PyIter_Next(iterator.get())) {
                          const owned held {item};
                          terms.push_back(sb::caster<integer>::from_python(held.get()));
                        }
                        if (PyErr_Occurred() != nullptr) {
                          throw sb::error_already_set {};
                        }
                        return terms_of(algebraical::from_continued_fraction(terms));
                      });
  }

  PyObject* convergents(const integer& numerator,
                        const integer& denominator)
  {
    return translated([&] {
                        const rational              x {from_terms(numerator, denominator)};
                        const std::vector<rational> steps {computed(large(denominator), [&] { return algebraical::convergents(x); })};
                        return list_of(steps, [](const rational& c) { return terms_of(c); });
                      });
  }

  PyObject* limit_denominator(const integer& numerator,
                              const integer& denominator,
                              const integer& bound)
  {
    return translated([&] {
                        return terms_of(algebraical::limit_denominator(from_terms(numerator, denominator), bound));
                      });
  }

  PyObject* simplest_between(const integer& low_numerator,
                             const integer& low_denominator,
                             const integer& high_numerator,
                             const integer& high_denominator)
  {
    return translated([&] {
                        return terms_of(algebraical::simplest_between(from_terms(low_numerator, low_denominator),
                                                                      from_terms(high_numerator, high_denominator)));
                      });
  }

  // Number theory.

  bool is_prime(const integer& n)
  {
    return translated([&] { return computed(large(n), [&] { return nt::is_prime(n); }); });
  }

  integer next_prime(const integer& n)
  {
    return translated([&] { return computed(large(n), [&] { return nt::next_prime(n); }); });
  }

  integer prev_prime(const integer& n)
  {
    return translated([&] { return computed(large(n), [&] { return nt::prev_prime(n); }); });
  }

  PyObject* primes_up_to(std::uint64_t n)
  {
    return translated([&] {
                        constexpr std::uint64_t  release_above {1U << 16U};
                        const std::vector<std::uint64_t> primes {computed(n > release_above, [&] { return nt::primes_up_to(n); })};
                        return list_of(primes, [](std::uint64_t p) { return PyLong_FromUnsignedLongLong(p); });
                      });
  }

  int jacobi(const integer& a,
             const integer& n)
  {
    return translated([&] { return nt::jacobi(a, n); });
  }

  int kronecker(const integer& a,
                const integer& n)
  {
    return translated([&] { return nt::kronecker(a, n); });
  }

  // The factorisation as a list of (prime, exponent) pairs, ascending. Always without the GIL: Pollard's rho can run
  // long on a small number.
  PyObject* factor(const integer& n)
  {
    return translated([&] {
                        const std::vector<nt::prime_power> factors {computed(true, [&] { return nt::factor(n); })};
                        return list_of(factors, [](const nt::prime_power& f) {
                                         return tuple_of(owned {to_python(f.prime)}, owned {PyLong_FromUnsignedLongLong(f.exponent)});
                                       });
                      });
  }

  PyObject* perfect_power(const integer& n)
  {
    return translated([&] {
                        const nt::integer_power out {computed(large(n), [&] { return nt::perfect_power(n); })};
                        return tuple_of(owned {to_python(out.base)}, owned {PyLong_FromUnsignedLongLong(out.exponent)});
                      });
  }

  integer totient(const integer& n)
  {
    return translated([&] { return computed(true, [&] { return nt::totient(n); }); });
  }

  int moebius(const integer& n)
  {
    return translated([&] { return computed(true, [&] { return nt::moebius(n); }); });
  }

  PyObject* divisors(const integer& n)
  {
    return translated([&] {
                        const std::vector<integer> out {computed(true, [&] { return nt::divisors(n); })};
                        return list_of(out, [](const integer& d) { return to_python(d); });
                      });
  }

  PyObject* sqrt_mod(const integer& a,
                     const integer& p)
  {
    return translated([&] {
                        const std::optional<integer> root {computed(large(p), [&] { return nt::sqrt_mod(a, p); })};
                        return root ? to_python(*root) : Py_NewRef(Py_None);
                      });
  }

  integer multiplicative_order(const integer& a,
                               const integer& n)
  {
    return translated([&] { return computed(true, [&] { return nt::multiplicative_order(a, n); }); });
  }

  bool is_primitive_root(const integer& a,
                         const integer& n)
  {
    return translated([&] { return computed(true, [&] { return nt::is_primitive_root(a, n); }); });
  }

  PyObject* primitive_root(const integer& n)
  {
    return translated([&] {
                        const std::optional<integer> root {computed(true, [&] { return nt::primitive_root(n); })};
                        return root ? to_python(*root) : Py_NewRef(Py_None);
                      });
  }

  PyObject* discrete_log(const integer& a,
                         const integer& base,
                         const integer& n)
  {
    return translated([&] {
                        const std::optional<integer> log {computed(true, [&] { return nt::discrete_log(a, base, n); })};
                        return log ? to_python(*log) : Py_NewRef(Py_None);
                      });
  }

  // The CRT of the pairs (residue, modulus) of an iterable: (residue, modulus), or None when they contradict.
  PyObject* crt(PyObject* pairs)
  {
    return translated([&] {
                        std::vector<nt::congruence> system;
                        owned                       iterator {PyObject_GetIter(pairs)};
                        while (PyObject* item = PyIter_Next(iterator.get())) {
                          const owned held {item};
                          if (PyTuple_Check(held.get()) == 0 || PyTuple_Size(held.get()) != 2) {
                            throw sb::cast_error {"crt: expected (residue, modulus) pairs, got " + sb::py_type_name(held.get())};
                          }
                          system.push_back({sb::caster<integer>::from_python(PyTuple_GetItem(held.get(), 0)),
                                            sb::caster<integer>::from_python(PyTuple_GetItem(held.get(), 1))});
                        }
                        if (PyErr_Occurred() != nullptr) {
                          throw sb::error_already_set {};
                        }
                        const std::optional<nt::congruence> out {nt::crt(system)};
                        if (!out) {
                          return Py_NewRef(Py_None);
                        }
                        return tuple_of(owned {to_python(out->residue)}, owned {to_python(out->modulus)});
                      });
  }
} // namespace

SCIFORGE_MODULE(_algebraical, "algebraical.error", m)
{
  m.def<&version>("version", "version() -> str\n\nThe version of AlgebraicAL this extension was built as.");
  m.def<&iroot>("iroot", "iroot(n, k) -> int", sb::arg("n"), sb::arg("k"));
  m.def<&isqrt_rem>("isqrt_rem", "isqrt_rem(n) -> (int, int)", sb::arg("n"));
  m.def<&is_perfect_square>("is_perfect_square", "is_perfect_square(n) -> bool", sb::arg("n"));
  m.def<&gcdext>("gcdext", "gcdext(a, b) -> (int, int, int)", sb::arg("a"), sb::arg("b"));
  m.def<&continued_fraction>("continued_fraction", "continued_fraction(p, q) -> list[int]", sb::arg("p"),
                             sb::arg("q"));
  m.def<&from_continued_fraction>("from_continued_fraction", "from_continued_fraction(terms) -> (int, int)",
                                  sb::arg("terms"));
  m.def<&convergents>("convergents", "convergents(p, q) -> list[(int, int)]", sb::arg("p"), sb::arg("q"));
  m.def<&limit_denominator>("limit_denominator", "limit_denominator(p, q, bound) -> (int, int)", sb::arg("p"),
                            sb::arg("q"), sb::arg("bound"));
  m.def<&simplest_between>("simplest_between", "simplest_between(p, q, r, s) -> (int, int)", sb::arg("p"),
                           sb::arg("q"), sb::arg("r"), sb::arg("s"));
  m.def<&is_prime>("is_prime", "is_prime(n) -> bool", sb::arg("n"));
  m.def<&next_prime>("next_prime", "next_prime(n) -> int", sb::arg("n"));
  m.def<&prev_prime>("prev_prime", "prev_prime(n) -> int", sb::arg("n"));
  m.def<&primes_up_to>("primes_up_to", "primes_up_to(n) -> list[int]", sb::arg("n"));
  m.def<&jacobi>("jacobi", "jacobi(a, n) -> int", sb::arg("a"), sb::arg("n"));
  m.def<&kronecker>("kronecker", "kronecker(a, n) -> int", sb::arg("a"), sb::arg("n"));
  m.def<&factor>("factor", "factor(n) -> list[(int, int)]", sb::arg("n"));
  m.def<&perfect_power>("perfect_power", "perfect_power(n) -> (int, int)", sb::arg("n"));
  m.def<&totient>("totient", "totient(n) -> int", sb::arg("n"));
  m.def<&moebius>("moebius", "moebius(n) -> int", sb::arg("n"));
  m.def<&divisors>("divisors", "divisors(n) -> list[int]", sb::arg("n"));
  m.def<&sqrt_mod>("sqrt_mod", "sqrt_mod(a, p) -> int | None", sb::arg("a"), sb::arg("p"));
  m.def<&crt>("crt", "crt(pairs) -> (int, int) | None", sb::arg("pairs"));
  m.def<&multiplicative_order>("multiplicative_order", "multiplicative_order(a, n) -> int", sb::arg("a"), sb::arg("n"));
  m.def<&is_primitive_root>("is_primitive_root", "is_primitive_root(a, n) -> bool", sb::arg("a"), sb::arg("n"));
  m.def<&primitive_root>("primitive_root", "primitive_root(n) -> int | None", sb::arg("n"));
  m.def<&discrete_log>("discrete_log", "discrete_log(a, base, n) -> int | None", sb::arg("a"), sb::arg("base"),
                       sb::arg("n"));
}
