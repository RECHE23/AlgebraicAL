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

#include <algorithm>
#include <atomic>
#include <chrono>
#include <compare>
#include <concepts>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <mutex>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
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
  // negative number) and invalid_argument become ValueError, a size or an exponent past a limit OverflowError, bad_alloc
  // MemoryError, anything else algebraical.error.
  // ------------------------------------------------------------------------------------------------------------------

  // Sets the Python error `type(message)`, the C++ message decoded as UTF-8 with a stray byte written `\xNN` rather
  // than refused, so that the error raised is never a UnicodeDecodeError (LogicAL's binding does the same).
  void set_error(PyObject*   type,
                 const char* message) noexcept
  {
    PyObject* text {PyUnicode_DecodeUTF8(message, static_cast<Py_ssize_t>(std::char_traits<char>::length(message)),
                                         "backslashreplace")};
    if (text != nullptr) {
      PyErr_SetObject(type, text);
      Py_DECREF(text);
    }
  }

  void set_python_error()
  {
    try {
      throw;
    }
    catch (const sb::error_already_set&) {
      // The Python error stands.
    }
    catch (const sb::cast_error& refused) {
      set_error(PyExc_TypeError, refused.what());
    }
    catch (const std::bad_alloc&) {
      PyErr_NoMemory();
    }
    catch (const algebraical::division_by_zero& refused) { // before its base, std::domain_error
      set_error(PyExc_ZeroDivisionError, refused.what());
    }
    catch (const std::domain_error& refused) {
      set_error(PyExc_ValueError, refused.what());
    }
    catch (const std::invalid_argument& refused) {
      set_error(PyExc_ValueError, refused.what());
    }
    catch (const std::length_error& refused) {
      set_error(PyExc_OverflowError, refused.what());
    }
    catch (const std::out_of_range& refused) {
      set_error(PyExc_OverflowError, refused.what());
    }
    catch (const std::range_error& refused) {    // a bigfloat's exponent past ±2^61
      set_error(PyExc_OverflowError, refused.what());
    }
    catch (const std::overflow_error& refused) { // a polynomial's exponent past 2^63 − 1
      set_error(PyExc_OverflowError, refused.what());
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

  // What a worker thread shares with its caller: whether it has ended, under a lock, and a way to wake the caller.
  struct worker_state
  {
    std::mutex              lock;
    std::condition_variable finished;
    bool                    done {false};
  };

  // Waits up to 50 ms, without the GIL, for the worker to end: whether it has.
  bool worker_ended(worker_state& state)
  {
    constexpr std::chrono::milliseconds slice   {50};
    const sb::scoped_gil_release        release {true};
    std::unique_lock<std::mutex>        held    {state.lock};
    return state.finished.wait_for(held, slice, [&state] { return state.done; });
  }

  // Runs `body(stop)`, a computation that polls the stop flag it is given: when `slow`, on a thread of its own without
  // the GIL, while this one takes the GIL back every 50 ms to run the signal handlers (PyErr_CheckSignals works on the
  // main thread alone, which is the one Ctrl-C reaches). A handler that raises, as Ctrl-C's does, sets the flag; the
  // computation stops at its next poll (a batch of primes or giant steps within a curve of ECM, one polynomial of the
  // sieve or one column of its elimination, one step of Pollard's rho) and
  // the handler's exception is raised. Otherwise `body(nullptr)` runs here, without the GIL.
  template <class F>
  auto interruptible(bool slow,
                     F && body)
  {
    using result = decltype(body(algebraical::stop_flag {}));
    if (!slow) {
      return computed(true, [&] { return body(algebraical::stop_flag {}); });
    }
    std::atomic<bool>     stop {false};
    std::optional<result> value;
    std::exception_ptr    failure;
    worker_state          state;
    // Joined on every way out, without the GIL (the worker may still need a unit of work to see the flag): a thread
    // left joinable would end the process. (std::jthread would do it, but not on every wheel's standard library.)
    struct joiner
    {
      std::thread thread;

      explicit joiner(std::thread&& started) :
        thread {std::move(started)}
      {}

      joiner(const joiner&)            = delete;
      joiner& operator=(const joiner&) = delete;
      joiner(joiner&&)                 = delete;
      joiner& operator=(joiner&&)      = delete;

      ~joiner()
      {
        const sb::scoped_gil_release release {true};
        thread.join();
      }
    };
    const joiner worker {std::thread {[&] {
                                        try {
                                          value.emplace(body(&stop));
                                        }
                                        catch (...) {
                                          failure = std::current_exception();
                                        }
                                        const std::scoped_lock held {state.lock};
                                        state.done = true;
                                        state.finished.notify_one();
                                      }}};
    while (!worker_ended(state)) {
      if (PyErr_CheckSignals() != 0) {
        stop.store(true, std::memory_order_relaxed);
        throw sb::error_already_set {}; // the handler's exception, KeyboardInterrupt for Ctrl-C, once joined
      }
    }
    if (failure) {
      std::rethrow_exception(failure);
    }
    return std::move(*value);
  }

  // Whether a factorisation of `n` may outlast a keystroke: past 100 bits, ECM's curves or the sieve.
  bool factor_may_be_slow(const integer& n)
  {
    constexpr std::size_t bits {100};
    return n.bit_length() > bits;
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

  // The factorisation as a list of (prime, exponent) pairs, ascending. Always without the GIL, and past 100 bits on a
  // thread of its own that Ctrl-C stops (see interruptible).
  PyObject* factor(const integer& n)
  {
    return translated([&] {
                        const std::vector<nt::prime_power> factors {
                          interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::factor(n, stop); })};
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
    return translated([&] { return interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::totient(n, stop); }); });
  }

  int moebius(const integer& n)
  {
    return translated([&] { return interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::moebius(n, stop); }); });
  }

  PyObject* divisors(const integer& n)
  {
    return translated([&] {
                        const std::vector<integer> out {
                          interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::divisors(n, stop); })};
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
    return translated([&] {
                        return interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::multiplicative_order(a, n, stop); });
                      });
  }

  bool is_primitive_root(const integer& a,
                         const integer& n)
  {
    return translated([&] {
                        return interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::is_primitive_root(a, n, stop); });
                      });
  }

  PyObject* primitive_root(const integer& n)
  {
    return translated([&] {
                        const std::optional<integer> root {
                          interruptible(factor_may_be_slow(n), [&](algebraical::stop_flag stop) { return nt::primitive_root(n, stop); })};
                        return root ? to_python(*root) : Py_NewRef(Py_None);
                      });
  }

  PyObject* discrete_log(const integer& a,
                         const integer& base,
                         const integer& n)
  {
    return translated([&] {
                        // Pollard's rho takes about √q steps for the order's largest prime q: past 40 bits of modulus,
                        // interruptible.
                        constexpr std::size_t        slow_bits {40};
                        const std::optional<integer> log {interruptible(n.bit_length() > slow_bits, [&](algebraical::stop_flag stop) {
                                                                          return nt::discrete_log(a, base, n, stop);
                                                                        })};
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

  // Polynomials, as lists of coefficients from the constant up: ints over the integers (ring 0) and modulo `modulus`
  // (ring 2), (numerator, denominator) pairs over the rationals (ring 1). The Python module algebraical.poly chooses
  // the ring and turns pairs into Fractions.

  struct integer_ring
  {
    using type = integer;

    static algebraical::polynomial<integer> read(PyObject* coefficients,
                                                 const integer& /* modulus */)
    {
      std::vector<integer> out;
      for_each_item(coefficients, [&](PyObject* item) { out.push_back(sb::caster<integer>::from_python(item)); });
      return algebraical::polynomial<integer> {std::move(out)};
    }

    static PyObject* write(const integer& c)
    {
      return to_python(c);
    }

    static integer entry(PyObject* item,
                         const integer& /* modulus */)
    {
      return sb::caster<integer>::from_python(item);
    }

    // Calls `body` on each item of an iterable, the item borrowed.
    template <class F>
    static void for_each_item(PyObject* iterable,
                              F&&       body)
    {
      const owned iterator {PyObject_GetIter(iterable)};
      while (PyObject* item = PyIter_Next(iterator.get())) {
        const owned held {item};
        body(held.get());
      }
      if (PyErr_Occurred() != nullptr) {
        throw sb::error_already_set {};
      }
    }
  };
  struct rational_ring
  {
    using type = rational;

    static algebraical::polynomial<rational> read(PyObject* coefficients,
                                                  const integer& /* modulus */)
    {
      std::vector<rational> out;
      integer_ring::for_each_item(coefficients, [&](PyObject* item) { out.push_back(entry(item, integer {})); });
      return algebraical::polynomial<rational> {std::move(out)};
    }

    static PyObject* write(const rational& c)
    {
      return terms_of(c);
    }

    static rational entry(PyObject* item,
                          const integer& /* modulus */)
    {
      if (PyTuple_Check(item) == 0 || PyTuple_Size(item) != 2) {
        throw sb::cast_error {"expected (numerator, denominator) pairs, got " + sb::py_type_name(item)};
      }
      return from_terms(sb::caster<integer>::from_python(PyTuple_GetItem(item, 0)),
                        sb::caster<integer>::from_python(PyTuple_GetItem(item, 1)));
    }
  };
  struct residue_ring
  {
    using type = algebraical::zmod;

    static algebraical::polynomial<algebraical::zmod> read(PyObject*      coefficients,
                                                           const integer& modulus)
    {
      std::vector<integer> out;
      integer_ring::for_each_item(coefficients, [&](PyObject* item) { out.push_back(sb::caster<integer>::from_python(item)); });
      return algebraical::polynomial<algebraical::zmod>::from_integers(out, modulus);
    }

    static PyObject* write(const algebraical::zmod& c)
    {
      return to_python(c.value());
    }

    static algebraical::zmod entry(PyObject*      item,
                                   const integer& modulus)
    {
      return algebraical::zmod {sb::caster<integer>::from_python(item), modulus};
    }
  };

  // Calls `body` with the ring numbered `ring`.
  template <class F>
  PyObject* on_ring(int  ring,
                    F && body)
  {
    switch (ring) {
      case 0:
        return body(integer_ring {});
      case 1:
        return body(rational_ring {});
      case 2:
        return body(residue_ring {});
      default:
        throw std::invalid_argument {"poly: unknown ring"};
    }
  }

  template <class Ring>
  PyObject* coefficients_of(const algebraical::polynomial<typename Ring::type>& p)
  {
    return list_of(p.coefficients(), [](const typename Ring::type& c) { return Ring::write(c); });
  }

  // A polynomial large enough that the work on it outlasts releasing and taking back the GIL.
  template <class R>
  bool heavy(const algebraical::polynomial<R>& p)
  {
    constexpr std::size_t coefficients {16};
    return p.coefficients().size() > coefficients;
  }

  // Whether a factorisation or a root isolation may outlast a keystroke: past 16 coefficients, or past 256 bits in one
  // (the modulus, for residues). Such a call runs on a thread of its own, which Ctrl-C stops.
  template <class R>
  bool may_be_slow(const algebraical::polynomial<R>& p)
  {
    constexpr std::size_t bits {256};
    return heavy(p) || std::ranges::any_of(p.coefficients(), [](const R& c) {
                                             if constexpr (std::same_as<R, algebraical::zmod>) {
                                               return c.modulus().bit_length() > bits;
                                             }
                                             else if constexpr (std::same_as<R, rational>) {
                                               return c.numerator().bit_length() + c.denominator().bit_length() > bits;
                                             }
                                             else {
                                               return c.bit_length() > bits;
                                             }
                                           });
  }

  PyObject* poly_mul(int            ring,
                     const integer& modulus,
                     PyObject*      a,
                     PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {Ring::read(a, modulus)};
                                         const auto y {Ring::read(b, modulus)};
                                         return coefficients_of<Ring>(computed(heavy(x) || heavy(y), [&] { return x * y; }));
                                       });
                      });
  }

  // The quotient and remainder over a field (the rationals or the residues).
  PyObject* poly_div_rem(int            ring,
                         const integer& modulus,
                         PyObject*      a,
                         PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto x {Ring::read(a, modulus)};
                                           const auto y {Ring::read(b, modulus)};
                                           const auto out {computed(heavy(x), [&] { return algebraical::div_rem(x, y); })};
                                           return tuple_of(owned {coefficients_of<Ring>(out.quotient)},
                                                           owned {coefficients_of<Ring>(out.remainder)});
                                         }
                                         else {
                                           throw std::invalid_argument {"poly: division needs a field"};
                                         }
                                       });
                      });
  }

  PyObject* poly_gcd(int            ring,
                     const integer& modulus,
                     PyObject*      a,
                     PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {Ring::read(a, modulus)};
                                         const auto y {Ring::read(b, modulus)};
                                         return coefficients_of<Ring>(computed(heavy(x) || heavy(y), [&] { return gcd(x, y); }));
                                       });
                      });
  }

  // g, s, t with s·a + t·b = g, over a field.
  PyObject* poly_gcdext(int            ring,
                        const integer& modulus,
                        PyObject*      a,
                        PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto x {Ring::read(a, modulus)};
                                           const auto y {Ring::read(b, modulus)};
                                           const auto out {computed(heavy(x) || heavy(y), [&] { return algebraical::gcdext(x, y); })};
                                           return tuple_of(owned {coefficients_of<Ring>(out.gcd)}, owned {coefficients_of<Ring>(out.s)},
                                                           owned {coefficients_of<Ring>(out.t)});
                                         }
                                         else {
                                           throw std::invalid_argument {"poly: gcdext needs a field"};
                                         }
                                       });
                      });
  }

  PyObject* poly_resultant(int            ring,
                           const integer& modulus,
                           PyObject*      a,
                           PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {Ring::read(a, modulus)};
                                         const auto y {Ring::read(b, modulus)};
                                         return Ring::write(computed(heavy(x) || heavy(y), [&] { return resultant(x, y); }));
                                       });
                      });
  }

  PyObject* poly_discriminant(int            ring,
                              const integer& modulus,
                              PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {Ring::read(a, modulus)};
                                         return Ring::write(computed(heavy(x), [&] { return discriminant(x); }));
                                       });
                      });
  }

  template <class Ring>
  PyObject* factorization_of(const algebraical::polynomial_factorization<typename Ring::type>& f)
  {
    owned factors {list_of(f.factors, [](const algebraical::polynomial_factor<typename Ring::type>& part) {
                             return tuple_of(owned {coefficients_of<Ring>(part.factor)},
                                             owned {PyLong_FromUnsignedLongLong(part.multiplicity)});
                           })};
    return tuple_of(owned {Ring::write(f.unit)}, owned {factors.release()});
  }

  // (unit, [(factor, multiplicity), ...]): the square-free decomposition (`full` false) or the factorisation.
  PyObject* poly_factor(int            ring,
                        const integer& modulus,
                        PyObject*      a,
                        bool           full)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {Ring::read(a, modulus)};
                                         if (!full) {
                                           return factorization_of<Ring>(interruptible(may_be_slow(x), [&](algebraical::stop_flag stop) {
                                                                                         if constexpr (std::same_as<typename Ring::type, algebraical::zmod>) {
                                                                                           return algebraical::square_free_decomposition(x, stop);
                                                                                         }
                                                                                         else {
                                                                                           return algebraical::square_free_decomposition(x);
                                                                                         }
                                                                                       }));
                                         }
                                         return factorization_of<Ring>(interruptible(may_be_slow(x), [&](algebraical::stop_flag stop) {
                                                                                       return algebraical::factor(x, stop);
                                                                                     }));
                                       });
                      });
  }

  // [(root, multiplicity), ...], increasing: in the field of the residues, or the rational roots.
  PyObject* poly_roots(int            ring,
                       const integer& modulus,
                       PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x   {Ring::read(a, modulus)};
                                         const auto out {interruptible(may_be_slow(x), [&](algebraical::stop_flag stop) {
                                                                         return algebraical::roots(x, stop);
                                                                       })};
                                         using Root = typename decltype(out)::value_type;
                                         return list_of(out, [](const Root& root) {
                                                          if constexpr (std::same_as<decltype(root.value), algebraical::zmod>) {
                                                            return tuple_of(owned {to_python(root.value.value())},
                                                                            owned {PyLong_FromUnsignedLongLong(root.multiplicity)});
                                                          }
                                                          else {
                                                            return tuple_of(owned {terms_of(root.value)},
                                                                            owned {PyLong_FromUnsignedLongLong(root.multiplicity)});
                                                          }
                                                        });
                                       });
                      });
  }

  bool poly_is_irreducible(const integer& modulus,
                           PyObject*      a)
  {
    return translated([&] {
                        const auto x {residue_ring::read(a, modulus)};
                        return interruptible(may_be_slow(x), [&](algebraical::stop_flag stop) {
                                               return algebraical::is_irreducible(x, stop);
                                             });
                      });
  }

  // Matrices, as lists of rows, their entries as for polynomials. The Python module algebraical.matrix chooses the
  // ring. A matrix of no row is 0 × 0.

  // The context of a ring: the modulus for the residues, none otherwise.
  template <class Ring>
  typename algebraical::ring_traits<typename Ring::type>::context_type ring_context(const integer& modulus)
  {
    if constexpr (std::same_as<typename Ring::type, algebraical::zmod>) {
      return modulus;
    }
    else {
      return {};
    }
  }

  template <class Ring>
  algebraical::matrix<typename Ring::type> matrix_of(PyObject*      rows,
                                                     const integer& modulus)
  {
    std::vector<typename Ring::type> entries;
    std::vector<std::size_t>         lengths;
    integer_ring::for_each_item(rows, [&](PyObject* row) {
                                  std::size_t length {0};
                                  integer_ring::for_each_item(row, [&](PyObject* item) {
                                                                entries.push_back(Ring::entry(item, modulus));
                                                                ++length;
                                                              });
                                  lengths.push_back(length);
                                });
    const std::size_t columns {algebraical::detail::common_length(lengths)};
    return algebraical::matrix<typename Ring::type> {lengths.size(), columns, std::move(entries),
                                                     ring_context<Ring>(modulus)};
  }

  template <class Ring>
  PyObject* rows_of(const algebraical::matrix<typename Ring::type>& a)
  {
    std::vector<std::size_t> rows(a.rows());
    for (std::size_t i {0}; i < rows.size(); ++i) {
      rows[i] = i;
    }
    std::vector<std::size_t> columns(a.columns());
    for (std::size_t j {0}; j < columns.size(); ++j) {
      columns[j] = j;
    }
    return list_of(rows, [&](std::size_t i) {
                     return list_of(columns, [&](std::size_t j) { return Ring::write(a(i, j)); });
                   });
  }

  // A matrix large enough that the work on it outlasts releasing and taking back the GIL.
  template <class R>
  bool heavy(const algebraical::matrix<R>& a)
  {
    constexpr std::size_t entries {64};
    return a.entries().size() > entries;
  }

  PyObject* mat_mul(int            ring,
                    const integer& modulus,
                    PyObject*      a,
                    PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {matrix_of<Ring>(a, modulus)};
                                         const auto y {matrix_of<Ring>(b, modulus)};
                                         return rows_of<Ring>(computed(heavy(x) || heavy(y), [&] { return x * y; }));
                                       });
                      });
  }

  // The determinant: by Bareiss's elimination over the integers, by Gauss's over a field.
  PyObject* mat_det(int            ring,
                    const integer& modulus,
                    PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {matrix_of<Ring>(a, modulus)};
                                         return Ring::write(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return determinant(x, stop); }));
                                       });
                      });
  }

  PyObject* mat_rank(int            ring,
                     const integer& modulus,
                     PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {matrix_of<Ring>(a, modulus)};
                                         return PyLong_FromSize_t(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return rank(x, stop); }));
                                       });
                      });
  }

  // (rows, [pivot columns]) of the reduced row echelon form, over a field.
  PyObject* mat_rref(int            ring,
                     const integer& modulus,
                     PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto x    {matrix_of<Ring>(a, modulus)};
                                           const auto form {interruptible(heavy(x), [&](algebraical::stop_flag stop) { return rref(x, stop); })};
                                           return tuple_of(owned {rows_of<Ring>(form.reduced)},
                                                           owned {list_of(form.pivots, [](std::size_t c) {
                                                                            return PyLong_FromSize_t(c);
                                                                          })});
                                         }
                                         else {
                                           throw std::invalid_argument {"matrix: elimination needs a field"};
                                         }
                                       });
                      });
  }

  // The kernel's basis as the columns of a matrix, over a field.
  PyObject* mat_kernel(int            ring,
                       const integer& modulus,
                       PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto x {matrix_of<Ring>(a, modulus)};
                                           return rows_of<Ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return kernel(x, stop); }));
                                         }
                                         else {
                                           throw std::invalid_argument {"matrix: the kernel needs a field"};
                                         }
                                       });
                      });
  }

  // X with A · X = B over a field; the inverse when `b` is None.
  PyObject* mat_solve(int            ring,
                      const integer& modulus,
                      PyObject*      a,
                      PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto x {matrix_of<Ring>(a, modulus)};
                                           if (b == Py_None) {
                                             return rows_of<Ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return inverse(x, stop); }));
                                           }
                                           const auto y {matrix_of<Ring>(b, modulus)};
                                           return rows_of<Ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return solve(x, y, stop); }));
                                         }
                                         else {
                                           throw std::invalid_argument {"matrix: solving needs a field"};
                                         }
                                       });
                      });
  }

  // The characteristic polynomial's coefficients, from the constant up (Berkowitz's; over Z and Q, multimodular from
  // order 12).
  PyObject* mat_charpoly(int            ring,
                         const integer& modulus,
                         PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {matrix_of<Ring>(a, modulus)};
                                         return coefficients_of<Ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) {
                                                                                      return characteristic_polynomial(x, stop);
                                                                                    }));
                                       });
                      });
  }

  // The Hermite normal form over the integers: its rows, with the transform's when `transform`.
  PyObject* mat_hermite(PyObject* a,
                        bool      transform)
  {
    return translated([&]() -> PyObject* {
                        const auto x {matrix_of<integer_ring>(a, integer {})};
                        if (!transform) {
                          return rows_of<integer_ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return algebraical::hermite_form(x, stop); }));
                        }
                        const auto out {interruptible(heavy(x), [&](algebraical::stop_flag stop) { return algebraical::hermite_with_transform(x, stop); })};
                        return tuple_of(owned {rows_of<integer_ring>(out.form)}, owned {rows_of<integer_ring>(out.transform)});
                      });
  }

  PyObject* mat_smith(PyObject* a)
  {
    return translated([&] {
                        const auto x {matrix_of<integer_ring>(a, integer {})};
                        return rows_of<integer_ring>(interruptible(heavy(x), [&](algebraical::stop_flag stop) { return algebraical::smith_form(x, stop); }));
                      });
  }

  // The LLL reduction with δ = numerator / denominator, with a floating-point pass first when `floating`: its rows,
  // with the transform's when `transform`.
  PyObject* mat_lll(PyObject*      a,
                    const integer& numerator,
                    const integer& denominator,
                    bool           transform,
                    bool           floating)
  {
    return translated([&]() -> PyObject* {
                        const auto     x {matrix_of<integer_ring>(a, integer {})};
                        const rational delta {numerator, denominator};
                        // Past 64 entries or 256 bits in one, on a thread of its own, which Ctrl-C stops.
                        constexpr std::size_t bits {256};
                        const bool            slow {heavy(x) || std::ranges::any_of(x.entries(), [](const integer& e) {
                                                                                      return e.bit_length() > bits;
                                                                                    })};
                        if (!transform) {
                          return rows_of<integer_ring>(interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                       return floating ? algebraical::lll_floating(x, delta, stop) :
                                                                                         algebraical::lll(x, delta, stop);
                                                                     }));
                        }
                        const auto out {interruptible(slow, [&](algebraical::stop_flag stop) {
                                                        return floating ? algebraical::lll_floating_with_transform(x, delta, stop) :
                                                                          algebraical::lll_with_transform(x, delta, stop);
                                                      })};
                        return tuple_of(owned {rows_of<integer_ring>(out.form)}, owned {rows_of<integer_ring>(out.transform)});
                      });
  }

  // ------------------------------------------------------------------------------------------------------------------
  // The real layer. A bigfloat crosses as (kind, negative, magnitude, exponent, precision): kind 0 for a finite value
  // (magnitude 0 for a zero), 1 for an infinity, 2 for NaN; a ball as (midpoint, radius). A rounding is 0 to 5 in
  // rounding_mode's order. The Python module algebraical.real wraps them in BigFloat and Ball.
  // ------------------------------------------------------------------------------------------------------------------

  using algebraical::real::ball;
  using algebraical::real::bigfloat;
  using algebraical::real::rounding_mode;

  // Past this precision a computation releases the GIL; past this exponent too, the argument reduction of the circular
  // functions taking as many bits of π (sin(1e100000) at 53 bits).
  constexpr std::size_t  heavy_precision {1024};
  constexpr std::int64_t heavy_exponent  {4096};

  bool heavy(const bigfloat& x)
  {
    return x.precision() > heavy_precision ||
           (x.is_finite() && !x.is_zero() && (x.exponent() > heavy_exponent || x.exponent() < -heavy_exponent));
  }

  // The special functions, slow at any precision (Stirling's series, erf's), release the GIL always.
  bool special(const std::string& name)
  {
    return name == "gamma" || name == "lgamma" || name == "digamma" || name == "erf" || name == "erfc";
  }

  // The operations of two operands, which need both; the constants, which need none.
  bool binary(const std::string& name)
  {
    return name == "add" || name == "sub" || name == "mul" || name == "div";
  }

  // The operations computed by a series, the only ones a stop flag reaches: the constants and the functions but the
  // square root and the rounding. The others, past the threshold, only release the GIL: a thread costs more.
  bool series(const std::string& name)
  {
    return !binary(name) && name != "sqrt" && name != "round";
  }

  bool constant(const std::string& name)
  {
    return name == "pi" || name == "log_two";
  }

  // The operands an operation needs are there (the wrappers always pass them; a direct call may not).
  void check_operands(const std::string& name,
                      PyObject*          x,
                      PyObject*          y)
  {
    if ((!constant(name) && x == Py_None) || (binary(name) && y == Py_None)) {
      throw std::invalid_argument {"real: missing operand for " + name};
    }
  }

  // A text past this length is read or written without the GIL.
  constexpr std::size_t long_text {1000};

  rounding_mode mode_of(int mode)
  {
    constexpr int modes {6};
    if (mode < 0 || mode >= modes) {
      throw std::invalid_argument {"real: unknown rounding"};
    }
    return static_cast<rounding_mode>(mode);
  }

  bigfloat real_of(PyObject* value)
  {
    constexpr Py_ssize_t fields {5};
    if (PyTuple_Check(value) == 0 || PyTuple_Size(value) != fields) {
      throw sb::cast_error {"real: expected (kind, negative, magnitude, exponent, precision), got " +
                            sb::py_type_name(value)};
    }
    const int         kind      {sb::caster<int>::from_python(PyTuple_GetItem(value, 0))};
    const bool        negative  {sb::caster<bool>::from_python(PyTuple_GetItem(value, 1))};
    const std::size_t precision {sb::caster<std::size_t>::from_python(PyTuple_GetItem(value, 4))};
    if (kind < 0 || kind > 2) {
      throw std::invalid_argument {"real: unknown kind " + std::to_string(kind)};
    }
    if (kind == 2) {
      return bigfloat::nan(precision);
    }
    if (kind == 1) {
      return bigfloat::infinity(negative, precision);
    }
    const integer magnitude {sb::caster<integer>::from_python(PyTuple_GetItem(value, 2))};
    if (magnitude.is_negative()) {
      throw std::invalid_argument {"real: negative magnitude"};
    }
    if (magnitude.is_zero()) {
      return bigfloat::zero(negative, precision);
    }
    const std::int64_t exponent {sb::caster<std::int64_t>::from_python(PyTuple_GetItem(value, 3))};
    return bigfloat::from_parts(negative ? -magnitude : magnitude, exponent, precision);
  }

  PyObject* real_tuple(const bigfloat& x)
  {
    long         kind      {0};
    integer      magnitude {};
    std::int64_t exponent  {0};
    if (x.is_nan()) {
      kind = 2;
    }
    else if (x.is_infinite()) {
      kind = 1;
    }
    else if (!x.is_zero()) {
      magnitude = algebraical::abs(x.mantissa());
      exponent  = x.exponent();
    }
    return tuple_of(owned {PyLong_FromLong(kind)}, owned {PyBool_FromLong(x.is_negative() ? 1 : 0)},
                    owned {to_python(magnitude)}, owned {PyLong_FromLongLong(exponent)},
                    owned {PyLong_FromSize_t(x.precision())});
  }

  bigfloat real_function(const std::string&     name,
                         const bigfloat&        x,
                         std::size_t            p,
                         rounding_mode          r,
                         algebraical::stop_flag stop)
  {
    namespace real = algebraical::real;
    if (name == "sqrt") {
      return sqrt(x, p, r);
    }
    if (name == "round") {
      return round(x, p, r);
    }
    if (name == "exp") {
      return real::exp(x, p, r, stop);
    }
    if (name == "log") {
      return real::log(x, p, r, stop);
    }
    if (name == "sin") {
      return real::sin(x, p, r, stop);
    }
    if (name == "cos") {
      return real::cos(x, p, r, stop);
    }
    if (name == "tan") {
      return real::tan(x, p, r, stop);
    }
    if (name == "asin") {
      return real::asin(x, p, r, stop);
    }
    if (name == "acos") {
      return real::acos(x, p, r, stop);
    }
    if (name == "atan") {
      return real::atan(x, p, r, stop);
    }
    if (name == "sinh") {
      return real::sinh(x, p, r, stop);
    }
    if (name == "cosh") {
      return real::cosh(x, p, r, stop);
    }
    if (name == "tanh") {
      return real::tanh(x, p, r, stop);
    }
    if (name == "asinh") {
      return real::asinh(x, p, r, stop);
    }
    if (name == "acosh") {
      return real::acosh(x, p, r, stop);
    }
    if (name == "atanh") {
      return real::atanh(x, p, r, stop);
    }
    if (name == "gamma") {
      return real::gamma(x, p, r, stop);
    }
    if (name == "lgamma") {
      return real::lgamma(x, p, r, stop);
    }
    if (name == "digamma") {
      return real::digamma(x, p, r, stop);
    }
    if (name == "erf") {
      return real::erf(x, p, r, stop);
    }
    if (name == "erfc") {
      return real::erfc(x, p, r, stop);
    }
    throw std::invalid_argument {"real: unknown function " + name};
  }

  //! The operation `name` of `real_op` on `a` and `b`. \param[in] name The operation. \param[in] a The first operand.
  //! \param[in] b The second operand. \param[in] p The precision. \param[in] r The rounding. \param[in] stop Polled
  //! by the long computations; null for none. \return The result.
  bigfloat real_operation(const std::string&     name,
                          const bigfloat&        a,
                          const bigfloat&        b,
                          std::size_t            p,
                          rounding_mode          r,
                          algebraical::stop_flag stop)
  {
    if (name == "pi") {
      return algebraical::real::pi(p, r, stop);
    }
    if (name == "log_two") {
      return algebraical::real::log_two(p, r, stop);
    }
    if (name == "add") {
      return add(a, b, p, r);
    }
    if (name == "sub") {
      return sub(a, b, p, r);
    }
    if (name == "mul") {
      return mul(a, b, p, r);
    }
    if (name == "div") {
      return div(a, b, p, r);
    }
    return real_function(name, a, p, r, stop);
  }

  PyObject* real_op(const std::string& name,
                    std::size_t        precision,
                    int                mode,
                    PyObject*          x,
                    PyObject*          y)
  {
    return translated([&] {
                        const rounding_mode r {mode_of(mode)};
                        // The operands read while the GIL is held: a long computation releases it.
                        check_operands(name, x, y);
                        bigfloat a {};
                        bigfloat b {};
                        if (x != Py_None) {
                          a = real_of(x);
                        }
                        if (y != Py_None) {
                          b = real_of(y);
                        }
                        const bool slow {precision > heavy_precision || heavy(a) || heavy(b)};
                        // Past the threshold, a series runs on a worker thread that Ctrl-C stops; the rest, and below
                        // it the special functions, here with the GIL released.
                        if (slow && series(name)) {
                          return real_tuple(interruptible(true, [&](algebraical::stop_flag stop) {
                                                            return real_operation(name, a, b, precision, r, stop);
                                                          }));
                        }
                        return real_tuple(computed(slow || special(name), [&] {
                                                     return real_operation(name, a, b, precision, r, nullptr);
                                                   }));
                      });
  }

  PyObject* real_from_ratio(const integer& numerator,
                            const integer& denominator,
                            std::size_t    precision,
                            int            mode)
  {
    return translated([&] {
                        const rounding_mode r {mode_of(mode)};
                        return real_tuple(computed(precision > heavy_precision || large(numerator) || large(denominator),
                                                   [&] { return bigfloat {rational {numerator, denominator}, precision, r}; }));
                      });
  }

  PyObject* real_from_text(const std::string& text,
                           std::size_t        precision,
                           int                mode)
  {
    return translated([&] {
                        const rounding_mode r {mode_of(mode)};
                        return real_tuple(computed(precision > heavy_precision || text.size() > long_text,
                                                   [&] { return bigfloat::from_string(text, precision, r); }));
                      });
  }

  std::string real_to_text(PyObject*   x,
                           std::size_t digits,
                           int         mode)
  {
    return translated([&] {
                        const rounding_mode r {mode_of(mode)};
                        const bigfloat      a {real_of(x)};
                        return computed(digits > long_text || heavy(a), [&] { return a.to_string(digits, r); });
                      });
  }

  PyObject* real_to_ratio(PyObject* x)
  {
    return translated([&] {
                        const bigfloat a {real_of(x)};
                        return terms_of(computed(heavy(a), [&] { return a.to_rational(); }));
                      });
  }

  double real_to_double(PyObject* x)
  {
    return translated([&] { return real_of(x).to_double(); });
  }

  // −1, 0 or 1 as x is below, equal to or above y; 2 when unordered (a NaN).
  int real_compare(PyObject* x,
                   PyObject* y)
  {
    return translated([&] {
                        const std::partial_ordering order {real_of(x) <=> real_of(y)};
                        if (order == std::partial_ordering::less) {
                          return -1;
                        }
                        if (order == std::partial_ordering::greater) {
                          return 1;
                        }
                        return order == std::partial_ordering::equivalent ? 0 : 2;
                      });
  }

  ball ball_of(PyObject* value)
  {
    constexpr Py_ssize_t fields {2};
    if (PyTuple_Check(value) == 0 || PyTuple_Size(value) != fields) {
      throw sb::cast_error {"ball: expected (midpoint, radius), got " + sb::py_type_name(value)};
    }
    return ball {real_of(PyTuple_GetItem(value, 0)), real_of(PyTuple_GetItem(value, 1))};
  }

  PyObject* ball_tuple(const ball& b)
  {
    return tuple_of(owned {real_tuple(b.midpoint())}, owned {real_tuple(b.radius())});
  }

  ball ball_function(const std::string&     name,
                     const ball&            x,
                     std::size_t            p,
                     algebraical::stop_flag stop)
  {
    namespace real = algebraical::real;
    if (name == "sqrt") {
      return sqrt(x, p);
    }
    if (name == "exp") {
      return real::exp(x, p, stop);
    }
    if (name == "log") {
      return real::log(x, p, stop);
    }
    if (name == "sin") {
      return real::sin(x, p, stop);
    }
    if (name == "cos") {
      return real::cos(x, p, stop);
    }
    if (name == "tan") {
      return real::tan(x, p, stop);
    }
    if (name == "asin") {
      return real::asin(x, p, stop);
    }
    if (name == "acos") {
      return real::acos(x, p, stop);
    }
    if (name == "atan") {
      return real::atan(x, p, stop);
    }
    if (name == "sinh") {
      return real::sinh(x, p, stop);
    }
    if (name == "cosh") {
      return real::cosh(x, p, stop);
    }
    if (name == "tanh") {
      return real::tanh(x, p, stop);
    }
    if (name == "asinh") {
      return real::asinh(x, p, stop);
    }
    if (name == "acosh") {
      return real::acosh(x, p, stop);
    }
    if (name == "atanh") {
      return real::atanh(x, p, stop);
    }
    if (name == "gamma") {
      return real::gamma(x, p, stop);
    }
    if (name == "lgamma") {
      return real::lgamma(x, p, stop);
    }
    if (name == "digamma") {
      return real::digamma(x, p, stop);
    }
    if (name == "erf") {
      return real::erf(x, p, stop);
    }
    if (name == "erfc") {
      return real::erfc(x, p, stop);
    }
    throw std::invalid_argument {"ball: unknown function " + name};
  }

  //! The operation `name` of `ball_op` on `a` and `b`. \param[in] name The operation. \param[in] a The first operand.
  //! \param[in] b The second operand. \param[in] p The precision. \param[in] stop Polled by the long computations;
  //! null for none. \return The result.
  ball ball_operation(const std::string&     name,
                      const ball&            a,
                      const ball&            b,
                      std::size_t            p,
                      algebraical::stop_flag stop)
  {
    if (name == "pi") {
      return ball::pi(p, stop);
    }
    if (name == "log_two") {
      return ball::log_two(p, stop);
    }
    if (name == "add") {
      return add(a, b, p);
    }
    if (name == "sub") {
      return sub(a, b, p);
    }
    if (name == "mul") {
      return mul(a, b, p);
    }
    if (name == "div") {
      return div(a, b, p);
    }
    return ball_function(name, a, p, stop);
  }

  PyObject* ball_op(const std::string& name,
                    std::size_t        precision,
                    PyObject*          x,
                    PyObject*          y)
  {
    return translated([&] {
                        // The operands read while the GIL is held: a long computation releases it.
                        check_operands(name, x, y);
                        ball a {};
                        ball b {};
                        if (x != Py_None) {
                          a = ball_of(x);
                        }
                        if (y != Py_None) {
                          b = ball_of(y);
                        }
                        const bool slow {precision > heavy_precision || heavy(a.midpoint()) || heavy(b.midpoint())};
                        // Past the threshold, a series runs on a worker thread that Ctrl-C stops; the rest, and below
                        // it the special functions, here with the GIL released.
                        if (slow && series(name)) {
                          return ball_tuple(interruptible(true, [&](algebraical::stop_flag stop) {
                                                            return ball_operation(name, a, b, precision, stop);
                                                          }));
                        }
                        return ball_tuple(computed(slow || special(name), [&] {
                                                     return ball_operation(name, a, b, precision, nullptr);
                                                   }));
                      });
  }

  PyObject* ball_from_ratio(const integer& numerator,
                            const integer& denominator,
                            std::size_t    precision)
  {
    return translated([&] {
                        return ball_tuple(computed(precision > heavy_precision || large(numerator) || large(denominator),
                                                   [&] { return ball {rational {numerator, denominator}, precision}; }));
                      });
  }

  // "contains" (y a real), "contains_ball" or "overlaps" (y a ball).
  bool ball_relation(const std::string& name,
                     PyObject*          x,
                     PyObject*          y)
  {
    return translated([&] {
                        const ball a {ball_of(x)};
                        if (name == "contains") {
                          return a.contains(real_of(y));
                        }
                        if (name == "contains_ball") {
                          return a.contains(ball_of(y));
                        }
                        if (name == "overlaps") {
                          return overlaps(a, ball_of(y));
                        }
                        throw std::invalid_argument {"ball: unknown relation " + name};
                      });
  }

  // The real roots of an integer (ring 0) or rational (ring 1) polynomial, increasing: [((p, q), (r, s), multiplicity),
  // ...], the isolating intervals with rational ends, for a precision of 0; otherwise [(ball, multiplicity), ...], a
  // ball as ball_tuple gives it.
  PyObject* poly_real_roots(int         ring,
                            PyObject*   a,
                            std::size_t precision)
  {
    return translated([&] {
                        if (ring == 2) {
                          throw std::invalid_argument {"poly: real roots need integer or rational coefficients"};
                        }
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         if constexpr (std::same_as<typename Ring::type, algebraical::zmod>) {
                                           return static_cast<PyObject*>(nullptr); // refused above
                                         }
                                         else {
                                           const auto x    {Ring::read(a, integer {})};
                                           const bool slow {may_be_slow(x) || precision > heavy_precision};
                                           if (precision == 0) {
                                             const auto out {interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                             return algebraical::real_root_intervals(x, stop);
                                                                           })};
                                             return list_of(out, [](const algebraical::real_root_interval& root) {
                                                              return tuple_of(owned {terms_of(root.lower)},
                                                                              owned {terms_of(root.upper)},
                                                                              owned {PyLong_FromUnsignedLongLong(root.multiplicity)});
                                                            });
                                           }
                                           const auto out {interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                           return algebraical::real_roots(x, precision, stop);
                                                                         })};
                                           return list_of(out, [](const algebraical::real_root& root) {
                                                            return tuple_of(owned {ball_tuple(root.value)},
                                                                            owned {PyLong_FromUnsignedLongLong(root.multiplicity)});
                                                          });
                                         }
                                       });
                      });
  }

  // [(real ball, imaginary ball, multiplicity), ...]: the complex roots of an integer (ring 0) or rational (ring 1)
  // polynomial, each part a ball as ball_tuple gives it.
  PyObject* poly_complex_roots(int         ring,
                               PyObject*   a,
                               std::size_t precision)
  {
    return translated([&] {
                        if (ring == 2) {
                          throw std::invalid_argument {"poly: complex roots need integer or rational coefficients"};
                        }
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         if constexpr (std::same_as<typename Ring::type, algebraical::zmod>) {
                                           return static_cast<PyObject*>(nullptr); // refused above
                                         }
                                         else {
                                           const auto x    {Ring::read(a, integer {})};
                                           const bool slow {may_be_slow(x) || precision > heavy_precision};
                                           const auto out {interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                           return algebraical::complex_roots(x, precision, stop);
                                                                         })};
                                           return list_of(out, [](const algebraical::complex_root& root) {
                                                            return tuple_of(owned {ball_tuple(root.value.real())},
                                                                            owned {ball_tuple(root.value.imaginary())},
                                                                            owned {PyLong_FromUnsignedLongLong(root.multiplicity)});
                                                          });
                                         }
                                       });
                      });
  }

  // ------------------------------------------------------------------------------------------------------------------
  // Multivariate polynomials, as lists of (exponent tuple, coefficient) pairs, the coefficient as the ring's `entry`
  // reads it, in `variables` variables; the Python module algebraical.mpoly turns them into dicts.

  // The context of the ring numbered as Ring: the modulus for residues, none otherwise.
  template <class Ring>
  typename algebraical::ring_traits<typename Ring::type>::context_type mpoly_context(const integer& modulus)
  {
    if constexpr (std::same_as<typename Ring::type, algebraical::zmod>) {
      return modulus;
    }
    else {
      return {};
    }
  }

  // An exponent, a nonnegative int, as 64 bits even where std::size_t has 32 (past them OverflowError).
  std::uint64_t exponent_of(PyObject* e)
  {
    const unsigned long long value {PyLong_AsUnsignedLongLong(e)};
    if (value == ~0ULL && PyErr_Occurred() != nullptr) {
      throw sb::error_already_set {};
    }
    return value;
  }

  template <class Ring>
  algebraical::mpolynomial<typename Ring::type> read_mpoly(PyObject*                   terms,
                                                           std::size_t                 variables,
                                                           const integer&              modulus,
                                                           algebraical::monomial_order order = algebraical::monomial_order::lex)
  {
    std::vector<algebraical::monomial_term<typename Ring::type>> out;
    integer_ring::for_each_item(terms, [&](PyObject* item) {
                                  if (PyTuple_Check(item) == 0 || PyTuple_Size(item) != 2) {
                                    throw sb::cast_error {"expected (exponents, coefficient) pairs, got " + sb::py_type_name(item)};
                                  }
                                  std::vector<std::uint64_t> exponents;
                                  integer_ring::for_each_item(PyTuple_GetItem(item, 0), [&](PyObject* e) {
                                                                exponents.push_back(exponent_of(e));
                                                              });
                                  out.push_back({.exponents   = std::move(exponents),
                                                 .coefficient = Ring::entry(PyTuple_GetItem(item, 1), modulus)});
                                });
    return algebraical::mpolynomial<typename Ring::type>::from_terms(variables, out, mpoly_context<Ring>(modulus), order);
  }

  // A monomial order from its number: 0 lex, 1 grlex, 2 grevlex.
  algebraical::monomial_order order_of(int order)
  {
    switch (order) {
      case 0:
        return algebraical::monomial_order::lex;
      case 1:
        return algebraical::monomial_order::grlex;
      case 2:
        return algebraical::monomial_order::grevlex;
      default:
        throw std::invalid_argument {"mpoly: unknown monomial order"};
    }
  }

  // Polynomials over a field (the rationals, the residues modulo a prime) read from a list of term lists.
  template <class Ring>
  std::vector<algebraical::mpolynomial<typename Ring::type>> read_mpolys(PyObject*                   polys,
                                                                         std::size_t                 variables,
                                                                         const integer&              modulus,
                                                                         algebraical::monomial_order order)
  {
    std::vector<algebraical::mpolynomial<typename Ring::type>> out;
    integer_ring::for_each_item(polys, [&](PyObject* p) { out.push_back(read_mpoly<Ring>(p, variables, modulus, order)); });
    return out;
  }

  template <class Ring>
  PyObject* terms_of_mpoly(const algebraical::mpolynomial<typename Ring::type>& p)
  {
    owned out {PyList_New(static_cast<Py_ssize_t>(p.term_count()))};
    for (std::size_t k {0}; k < p.term_count(); ++k) {
      const std::span<const std::uint64_t> e         {p.exponents(k)};
      owned                                exponents {PyTuple_New(static_cast<Py_ssize_t>(e.size()))};
      for (std::size_t v {0}; v < e.size(); ++v) {
        PyTuple_SetItem(exponents.get(), static_cast<Py_ssize_t>(v), owned {PyLong_FromUnsignedLongLong(e[v])}.release());
      }
      PyList_SetItem(out.get(), static_cast<Py_ssize_t>(k),
                     tuple_of(owned {exponents.release()}, owned {Ring::write(p.coefficient(k))})); // steals
    }
    return out.release();
  }

  // A polynomial large enough that the work on it outlasts releasing and taking back the GIL.
  template <class R>
  bool heavy(const algebraical::mpolynomial<R>& p)
  {
    constexpr std::size_t terms {16};
    return p.term_count() > terms;
  }

  PyObject* mpoly_mul(int            ring,
                      const integer& modulus,
                      std::size_t    variables,
                      PyObject*      a,
                      PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {read_mpoly<Ring>(a, variables, modulus)};
                                         const auto y {read_mpoly<Ring>(b, variables, modulus)};
                                         return terms_of_mpoly<Ring>(computed(heavy(x) || heavy(y), [&] { return x * y; }));
                                       });
                      });
  }

  PyObject* mpoly_divide(int            ring,
                         const integer& modulus,
                         std::size_t    variables,
                         PyObject*      a,
                         PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {read_mpoly<Ring>(a, variables, modulus)};
                                         const auto y {read_mpoly<Ring>(b, variables, modulus)};
                                         // Always without the GIL; past 16 terms or a total degree of 64 (two terms
                                         // may still be a long division), on a thread of its own, which Ctrl-C stops.
                                         constexpr std::int64_t degree {64};
                                         const bool             slow   {heavy(x) || heavy(y) || x.total_degree() > degree};
                                         const auto             q      {interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                                        return divide_if_exact(x, y, stop);
                                                                                      })};
                                         return q ? terms_of_mpoly<Ring>(*q) : Py_NewRef(Py_None);
                                       });
                      });
  }

  PyObject* mpoly_gcd(int            ring,
                      const integer& modulus,
                      std::size_t    variables,
                      PyObject*      a,
                      PyObject*      b)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {read_mpoly<Ring>(a, variables, modulus)};
                                         const auto y {read_mpoly<Ring>(b, variables, modulus)};
                                         // Without the GIL always; past 16 terms or a total degree of 64, on a thread
                                         // of its own, which Ctrl-C stops.
                                         constexpr std::int64_t degree {64};
                                         const bool slow {heavy(x) || heavy(y) || x.total_degree() > degree || y.total_degree() > degree};
                                         return terms_of_mpoly<Ring>(interruptible(slow, [&](algebraical::stop_flag stop) {
                                                                                     return gcd(x, y, stop);
                                                                                   }));
                                       });
                      });
  }

  PyObject* mpoly_factor(int            ring,
                         const integer& modulus,
                         std::size_t    variables,
                         PyObject*      a)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         using R = typename Ring::type;
                                         const auto x {read_mpoly<Ring>(a, variables, modulus)};
                                         // Without the GIL always; past 16 terms or a total degree of 16, on a
                                         // thread of its own, which Ctrl-C stops.
                                         constexpr std::int64_t                          degree {16};
                                         const algebraical::mpolynomial_factorization<R> f {interruptible(
                                                                                              heavy(x) || x.total_degree() > degree,
                                                                                              [&](algebraical::stop_flag stop) { return factor(x, stop); })};
                                         owned list {PyList_New(static_cast<Py_ssize_t>(f.factors.size()))};
                                         for (std::size_t k {0}; k < f.factors.size(); ++k) {
                                           PyList_SetItem(list.get(), static_cast<Py_ssize_t>(k),
                                                          tuple_of(owned {terms_of_mpoly<Ring>(f.factors[k].factor)},
                                                                   owned {PyLong_FromSize_t(f.factors[k].multiplicity)}));
                                         }
                                         return tuple_of(owned {Ring::write(f.unit)}, owned {list.release()});
                                       });
                      });
  }

  PyObject* mpoly_groebner(int            ring,
                           const integer& modulus,
                           std::size_t    variables,
                           int            order,
                           PyObject*      polys)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const auto generators {read_mpolys<Ring>(polys, variables, modulus, order_of(order))};
                                           const auto basis {interruptible(true, [&](algebraical::stop_flag stop) {
                                                                             return algebraical::groebner_basis<typename Ring::type>(generators, stop);
                                                                           })};
                                           owned out {PyList_New(static_cast<Py_ssize_t>(basis.size()))};
                                           for (std::size_t k {0}; k < basis.size(); ++k) {
                                             PyList_SetItem(out.get(), static_cast<Py_ssize_t>(k), terms_of_mpoly<Ring>(basis[k]));
                                           }
                                           return out.release();
                                         }
                                         else {
                                           throw std::invalid_argument {"mpoly: Gröbner bases need a field"};
                                         }
                                       });
                      });
  }

  PyObject* mpoly_reduce(int            ring,
                         const integer& modulus,
                         std::size_t    variables,
                         int            order,
                         PyObject*      f,
                         PyObject*      polys)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) -> PyObject* {
                                         if constexpr (algebraical::field<typename Ring::type>) {
                                           const algebraical::monomial_order o     {order_of(order)};
                                           const auto                        basis {read_mpolys<Ring>(polys, variables, modulus, o)};
                                           const auto                        p     {read_mpoly<Ring>(f, variables, modulus, o)};
                                           // Always on a thread of its own: a single term may take long (x^3000000 by x − y).
                                           return terms_of_mpoly<Ring>(interruptible(true, [&](algebraical::stop_flag stop) {
                                                                                       return algebraical::normal_form<typename Ring::type>(p, basis, stop);
                                                                                     }));
                                         }
                                         else {
                                           throw std::invalid_argument {"mpoly: normal forms need a field"};
                                         }
                                       });
                      });
  }

  // Whether `x^e` may outlast a keystroke, and so earns a thread of its own: a thread costs some 40 µs, the whole of
  // `(x + y)^3`. The result holds at most C(t − 1 + e, t − 1) terms of `x`'s t, and its last squaring multiplies half
  // the exponent's power by itself, at most that many squared products; past 4096 of them, or a coefficient past
  // 256 bits, it may be long.
  template <class R>
  bool power_may_be_slow(const algebraical::mpolynomial<R>& x,
                         std::uint64_t                      e)
  {
    constexpr double      products {4096};
    constexpr std::size_t bits     {256};
    const std::size_t     t        {x.term_count()};
    if (t < 2 || e < 3) {
      return false;
    }
    const double  terms {static_cast<double>(t)};
    const double  power {static_cast<double>(e)};
    const double  k     {std::min(terms - 1, power)}; // C(t − 1 + e, k), k the lesser of t − 1 and e
    const double  n     {(terms - 1) + power};
    double        bound {1};
    for (std::uint64_t i {1}; static_cast<double>(i) <= k && bound * bound <= products; ++i) {
      const double step {static_cast<double>(i)};
      bound = bound * (n - k + step) / step;
    }
    bool wide {false};
    for (std::size_t j {0}; j < t && !wide; ++j) {
      const R& c {x.coefficient(j)};
      if constexpr (std::same_as<R, algebraical::zmod>) {
        wide = c.modulus().bit_length() > bits;
      }
      else if constexpr (std::same_as<R, rational>) {
        wide = c.numerator().bit_length() + c.denominator().bit_length() > bits;
      }
      else {
        wide = c.bit_length() > bits;
      }
    }
    return wide || bound * bound > products;
  }

  PyObject* mpoly_pow(int            ring,
                      const integer& modulus,
                      std::size_t    variables,
                      PyObject*      a,
                      std::uint64_t  e)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         const auto x {read_mpoly<Ring>(a, variables, modulus)};
                                         return terms_of_mpoly<Ring>(interruptible(power_may_be_slow(x, e), [&](algebraical::stop_flag stop) {
                                                                                     return pow(x, e, stop);
                                                                                   }));
                                       });
                      });
  }

  PyObject* mpoly_derivative(int            ring,
                             const integer& modulus,
                             std::size_t    variables,
                             PyObject*      a,
                             std::size_t    index)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         return terms_of_mpoly<Ring>(read_mpoly<Ring>(a, variables, modulus).derivative(index));
                                       });
                      });
  }

  PyObject* mpoly_evaluate(int            ring,
                           const integer& modulus,
                           std::size_t    variables,
                           PyObject*      a,
                           PyObject*      point)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         using R = typename Ring::type;
                                         const auto     x {read_mpoly<Ring>(a, variables, modulus)};
                                         std::vector<R> values;
                                         integer_ring::for_each_item(point, [&](PyObject* item) {
                                                                       values.push_back(Ring::entry(item, modulus));
                                                                     });
                                         return Ring::write(x(std::span<const R> {values}));
                                       });
                      });
  }

  PyObject* mpoly_text(int            ring,
                       const integer& modulus,
                       std::size_t    variables,
                       PyObject*      a,
                       PyObject*      names)
  {
    return translated([&] {
                        return on_ring(ring, [&]<class Ring>(Ring) {
                                         std::vector<std::string> held;
                                         integer_ring::for_each_item(names, [&](PyObject* item) {
                                                                       held.push_back(sb::caster<std::string>::from_python(item));
                                                                     });
                                         const std::vector<std::string_view> views(held.begin(), held.end());
                                         const std::string text {read_mpoly<Ring>(a, variables, modulus).to_string(views)};
                                         return PyUnicode_FromStringAndSize(text.data(), static_cast<Py_ssize_t>(text.size()));
                                       });
                      });
  }

  // ------------------------------------------------------------------------------------------------------------------
  // Real algebraic numbers. One crosses as (minimal polynomial's coefficients, (p, q) lower end, (r, s) upper end), the
  // ends equal for a rational; the Python module algebraical.algebraic wraps it in RealAlgebraic.
  // ------------------------------------------------------------------------------------------------------------------

  using algebraical::real_algebraic;

  real_algebraic algebraic_of(PyObject* value)
  {
    constexpr Py_ssize_t fields {3};
    if (PyTuple_Check(value) == 0 || PyTuple_Size(value) != fields) {
      throw sb::cast_error {"algebraic: expected (coefficients, lower, upper), got " + sb::py_type_name(value)};
    }
    const auto ratio = [](PyObject* pair) {
                         if (PyTuple_Check(pair) == 0 || PyTuple_Size(pair) != 2) {
                           throw sb::cast_error {"algebraic: expected (p, q), got " + sb::py_type_name(pair)};
                         }
                         return from_terms(sb::caster<integer>::from_python(PyTuple_GetItem(pair, 0)),
                                           sb::caster<integer>::from_python(PyTuple_GetItem(pair, 1)));
                       };
    return real_algebraic::from_interval(integer_ring::read(PyTuple_GetItem(value, 0), integer {}),
                                         ratio(PyTuple_GetItem(value, 1)), ratio(PyTuple_GetItem(value, 2)));
  }

  PyObject* algebraic_tuple(const real_algebraic& x)
  {
    return tuple_of(owned {coefficients_of<integer_ring>(x.minimal_polynomial())}, owned {terms_of(x.lower())},
                    owned {terms_of(x.upper())});
  }

  // The distinct real roots of an integer (ring 0) or rational (ring 1) polynomial, increasing.
  PyObject* algebraic_roots(int       ring,
                            PyObject* a)
  {
    return translated([&] {
                        if (ring == 0) {
                          const auto x {integer_ring::read(a, integer {})};
                          return list_of(interruptible(true, [&](algebraical::stop_flag stop) { return real_algebraic::roots(x, stop); }), algebraic_tuple);
                        }
                        const auto x {rational_ring::read(a, integer {})};
                        return list_of(interruptible(true, [&](algebraical::stop_flag stop) { return real_algebraic::roots(x, stop); }), algebraic_tuple);
                      });
  }

  // add, sub, mul, div (x and y), neg, inv (x alone).
  PyObject* algebraic_op(const std::string& name,
                         PyObject*          x,
                         PyObject*          y)
  {
    return translated([&] {
                        // Both read while the GIL is held: the computation releases it.
                        const real_algebraic a {algebraic_of(x)};
                        real_algebraic       b {};
                        if (y != Py_None) {
                          b = algebraic_of(y);
                        }
                        // Two rationals add at once; anything else may take long, on a worker thread that Ctrl-C stops.
                        return algebraic_tuple(interruptible(!(a.is_rational() && b.is_rational()), [&](algebraical::stop_flag stop) {
                                                               if (name == "neg") {
                                                                 return -a;
                                                               }
                                                               if (name == "inv") {
                                                                 return a.reciprocal(stop);
                                                               }
                                                               if (name == "add") {
                                                                 return sum(a, b, stop);
                                                               }
                                                               if (name == "sub") {
                                                                 return sum(a, -b, stop);
                                                               }
                                                               if (name == "mul") {
                                                                 return product(a, b, stop);
                                                               }
                                                               if (name == "div") {
                                                                 return product(a, b.reciprocal(stop), stop);
                                                               }
                                                               // The exponent and the degree cross as integers.
                                                               if (name == "pow") {
                                                                 return pow(a, b.to_rational().numerator().to<std::int64_t>(), stop);
                                                               }
                                                               if (name == "root") {
                                                                 return root(a, b.to_rational().numerator().to<std::uint64_t>(), stop);
                                                               }
                                                               throw std::invalid_argument {"algebraic: unknown operation " +
                                                                                            name};
                                                             }));
                      });
  }

  // Whether narrowing an algebraic number to `precision` bits may outlast a keystroke: its minimal polynomial past
  // degree 16 or a coefficient past 1024 bits, or the precision past 1024 bits, as for the roots of a polynomial. Such
  // a call runs on a thread of its own, which Ctrl-C stops.
  bool algebraic_may_be_slow(const algebraical::polynomial<integer>& minimal,
                             std::size_t                             precision)
  {
    constexpr std::int64_t degrees {16};
    constexpr std::size_t  bits    {1024};
    return minimal.degree() > degrees || precision > bits ||
           std::ranges::any_of(minimal.coefficients(), [](const integer& c) { return c.bit_length() > bits; });
  }

  // The bits of a ball whose ends give `digits` significant digits, as to_string first takes them.
  std::size_t digits_precision(std::size_t digits)
  {
    return (digits * 4) + 16;
  }

  int algebraic_compare(PyObject* x,
                        PyObject* y)
  {
    // Each read while the GIL is held; the comparison without it. Two numbers whose intervals already part compare at
    // once. Others, when neither is slow to narrow, are first refined here at most 64 times, which decides `==` between
    // equal numbers and most orders in microseconds; past that, or for a slow number, both roots are refined on a
    // thread of their own, which Ctrl-C stops.
    constexpr std::size_t refinements_here {64};
    return translated([&] {
                        const real_algebraic a     {algebraic_of(x)};
                        const real_algebraic b     {algebraic_of(y)};
                        const bool           apart {(a.is_rational() && b.is_rational()) || a.upper() < b.lower() ||
                                                    b.upper() < a.lower()};
                        if (!apart && !algebraic_may_be_slow(a.minimal_polynomial(), 0) &&
                            !algebraic_may_be_slow(b.minimal_polynomial(), 0)) {
                          const std::optional<int> order {computed(true, [&] {
                                                                     return algebraical::detail::compare_within(a, b, refinements_here);
                                                                   })};
                          if (order.has_value()) {
                            return *order;
                          }
                        }
                        return interruptible(!apart, [&](algebraical::stop_flag stop) {
                                               return real_algebraic::compare(a, b, stop);
                                             });
                      });
  }

  PyObject* algebraic_ball(PyObject*   x,
                           std::size_t precision)
  {
    return translated([&] {
                        const real_algebraic a {algebraic_of(x)};
                        return ball_tuple(interruptible(algebraic_may_be_slow(a.minimal_polynomial(), precision),
                                                        [&](algebraical::stop_flag stop) { return a.to_ball(precision, stop); }));
                      });
  }

  std::string algebraic_text(PyObject*   x,
                             std::size_t digits)
  {
    return translated([&] {
                        const real_algebraic a {algebraic_of(x)};
                        return interruptible(algebraic_may_be_slow(a.minimal_polynomial(), digits_precision(digits)),
                                             [&](algebraical::stop_flag stop) { return a.to_string(digits, stop); });
                      });
  }

  double algebraic_double(PyObject* x)
  {
    return translated([&] {
                        const real_algebraic a {algebraic_of(x)};
                        return interruptible(algebraic_may_be_slow(a.minimal_polynomial(), 0),
                                             [&](algebraical::stop_flag stop) { return a.to_double(stop); });
                      });
  }

  // ------------------------------------------------------------------------------------------------------------------
  // Complex algebraic numbers. One crosses as (minimal polynomial's coefficients, index), which is canonical: the
  // Python class compares and hashes the tuple itself.
  // ------------------------------------------------------------------------------------------------------------------

  using algebraical::complex_algebraic;

  // A number as read while the GIL is held; made (its roots isolated, which takes long at a high degree) in the
  // computation, without the GIL.
  struct complex_algebraic_input
  {
    algebraical::polynomial<integer> minimal;
    std::size_t                      index {};

    [[nodiscard]] complex_algebraic make(algebraical::stop_flag stop = nullptr) const
    {
      return complex_algebraic::from_index(minimal, index, stop);
    }

    // Whether making the number and narrowing its ball to `precision` bits may outlast a keystroke.
    [[nodiscard]] bool may_be_slow(std::size_t precision) const
    {
      return algebraic_may_be_slow(minimal, precision);
    }
  };

  complex_algebraic_input complex_algebraic_of(PyObject* value)
  {
    if (PyTuple_Check(value) == 0 || PyTuple_Size(value) != 2) {
      throw sb::cast_error {"complex algebraic: expected (coefficients, index), got " + sb::py_type_name(value)};
    }
    return {.minimal = integer_ring::read(PyTuple_GetItem(value, 0), integer {}),
            .index   = sb::caster<integer>::from_python(PyTuple_GetItem(value, 1)).to<std::size_t>()};
  }

  PyObject* complex_algebraic_tuple(const complex_algebraic& z)
  {
    return tuple_of(owned {coefficients_of<integer_ring>(z.minimal_polynomial())},
                    owned {PyLong_FromSize_t(z.index())});
  }

  // The distinct complex roots of an integer (ring 0) or rational (ring 1) polynomial, factor by factor.
  PyObject* complex_algebraic_roots(int       ring,
                                    PyObject* a)
  {
    return translated([&] {
                        if (ring == 0) {
                          const auto x {integer_ring::read(a, integer {})};
                          return list_of(interruptible(true, [&](algebraical::stop_flag stop) { return complex_algebraic::roots(x, stop); }), complex_algebraic_tuple);
                        }
                        const auto x {rational_ring::read(a, integer {})};
                        return list_of(interruptible(true, [&](algebraical::stop_flag stop) { return complex_algebraic::roots(x, stop); }), complex_algebraic_tuple);
                      });
  }

  // add, sub, mul, div (x and y), pow (y an integer), same, neg, inv, conj (x alone), i (neither), real (x a real
  // algebraic number's tuple).
  PyObject* complex_algebraic_op(const std::string& name,
                                 PyObject*          x,
                                 PyObject*          y)
  {
    return translated([&] {
                        // Read while the GIL is held: the computation releases it.
                        if (name == "i") {
                          return complex_algebraic_tuple(computed(true, [] { return complex_algebraic::i(); }));
                        }
                        if (name == "real") {
                          const real_algebraic r {algebraic_of(x)};
                          return complex_algebraic_tuple(computed(true, [&] { return complex_algebraic {r}; }));
                        }
                        const complex_algebraic_input in_a {complex_algebraic_of(x)};
                        complex_algebraic_input       in_b {.minimal = algebraical::polynomial<integer> {integer {}, integer {1}}, .index = 0};
                        if (y != Py_None) {
                          in_b = complex_algebraic_of(y);
                        }
                        return complex_algebraic_tuple(interruptible(true, [&](algebraical::stop_flag stop) {
                                                                       complex_algebraic a {in_a.make(stop)};
                                                                       if (name == "same") { // made, so checked
                                                                         return a;
                                                                       }
                                                                       const complex_algebraic b {in_b.make(stop)};
                                                                       if (name == "neg") {
                                                                         return product(a, complex_algebraic {-1}, stop);
                                                                       }
                                                                       if (name == "inv") {
                                                                         return a.reciprocal(stop);
                                                                       }
                                                                       if (name == "conj") {
                                                                         return conj(a, stop);
                                                                       }
                                                                       if (name == "add") {
                                                                         return sum(a, b, stop);
                                                                       }
                                                                       if (name == "sub") {
                                                                         return sum(a, product(b, complex_algebraic {-1}, stop), stop);
                                                                       }
                                                                       if (name == "mul") {
                                                                         return product(a, b, stop);
                                                                       }
                                                                       if (name == "div") {
                                                                         return product(a, b.reciprocal(stop), stop);
                                                                       }
                                                                       if (name == "pow") {
                                                                         return pow(a, b.to_rational().numerator().to<std::int64_t>(), stop);
                                                                       }
                                                                       throw std::invalid_argument {"complex algebraic: unknown operation " +
                                                                                                    name};
                                                                     }));
                      });
  }

  // The real (imaginary false) or imaginary part, as a real algebraic number's tuple.
  PyObject* complex_algebraic_part(PyObject* x,
                                   bool      imaginary)
  {
    return translated([&] {
                        const complex_algebraic_input in {complex_algebraic_of(x)};
                        return algebraic_tuple(interruptible(true, [&](algebraical::stop_flag stop) {
                                                               const complex_algebraic a {in.make(stop)};
                                                               return imaginary ? a.imaginary(stop) : a.real(stop);
                                                             }));
                      });
  }

  // (real ball, imaginary ball), each as ball_tuple gives it.
  PyObject* complex_algebraic_ball(PyObject*   x,
                                   std::size_t precision)
  {
    return translated([&] {
                        const complex_algebraic_input         in {complex_algebraic_of(x)};
                        const algebraical::real::complex_ball b  {interruptible(in.may_be_slow(precision), [&](algebraical::stop_flag stop) {
                                                                                  return in.make(stop).to_ball(precision, stop);
                                                                                })};
                        return tuple_of(owned {ball_tuple(b.real())}, owned {ball_tuple(b.imaginary())});
                      });
  }

  std::string complex_algebraic_text(PyObject*   x,
                                     std::size_t digits)
  {
    return translated([&] {
                        const complex_algebraic_input in {complex_algebraic_of(x)};
                        return interruptible(in.may_be_slow(digits_precision(digits)), [&](algebraical::stop_flag stop) {
                                               return in.make(stop).to_string(digits, stop);
                                             });
                      });
  }

  // (real part, imaginary part), the nearest doubles.
  PyObject* complex_algebraic_doubles(PyObject* x)
  {
    return translated([&] {
                        const complex_algebraic_input   in {complex_algebraic_of(x)};
                        const std::pair<double, double> d  {interruptible(in.may_be_slow(0), [&](algebraical::stop_flag stop) {
                                                                            return in.make(stop).to_doubles(stop);
                                                                          })};
                        return tuple_of(owned {PyFloat_FromDouble(d.first)}, owned {PyFloat_FromDouble(d.second)});
                      });
  }

  bool complex_algebraic_is_real(PyObject* x)
  {
    return translated([&] {
                        const complex_algebraic_input in {complex_algebraic_of(x)};
                        return interruptible(in.may_be_slow(0), [&](algebraical::stop_flag stop) { return in.make(stop).is_real(); });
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
  m.def<&poly_mul>("poly_mul", "poly_mul(ring, modulus, a, b) -> list", sb::arg("ring"), sb::arg("modulus"),
                   sb::arg("a"), sb::arg("b"));
  m.def<&poly_div_rem>("poly_div_rem", "poly_div_rem(ring, modulus, a, b) -> (list, list)", sb::arg("ring"),
                       sb::arg("modulus"), sb::arg("a"), sb::arg("b"));
  m.def<&poly_gcd>("poly_gcd", "poly_gcd(ring, modulus, a, b) -> list", sb::arg("ring"), sb::arg("modulus"),
                   sb::arg("a"), sb::arg("b"));
  m.def<&poly_gcdext>("poly_gcdext", "poly_gcdext(ring, modulus, a, b) -> (list, list, list)", sb::arg("ring"),
                      sb::arg("modulus"), sb::arg("a"), sb::arg("b"));
  m.def<&poly_resultant>("poly_resultant", "poly_resultant(ring, modulus, a, b)", sb::arg("ring"),
                         sb::arg("modulus"), sb::arg("a"), sb::arg("b"));
  m.def<&poly_discriminant>("poly_discriminant", "poly_discriminant(ring, modulus, a)", sb::arg("ring"),
                            sb::arg("modulus"), sb::arg("a"));
  m.def<&poly_factor>("poly_factor", "poly_factor(ring, modulus, a, full) -> (unit, list[(list, int)])",
                      sb::arg("ring"), sb::arg("modulus"), sb::arg("a"), sb::arg("full"));
  m.def<&poly_roots>("poly_roots", "poly_roots(ring, modulus, a) -> list[(root, int)]", sb::arg("ring"),
                     sb::arg("modulus"), sb::arg("a"));
  m.def<&algebraic_roots>("algebraic_roots", "algebraic_roots(ring, a) -> list", sb::arg("ring"), sb::arg("a"));
  m.def<&algebraic_op>("algebraic_op", "algebraic_op(name, x, y) -> algebraic", sb::arg("name"), sb::arg("x"),
                       sb::arg("y"));
  m.def<&algebraic_compare>("algebraic_compare", "algebraic_compare(x, y) -> int", sb::arg("x"), sb::arg("y"));
  m.def<&algebraic_ball>("algebraic_ball", "algebraic_ball(x, precision) -> ball", sb::arg("x"),
                         sb::arg("precision"));
  m.def<&algebraic_text>("algebraic_text", "algebraic_text(x, digits) -> str", sb::arg("x"), sb::arg("digits"));
  m.def<&algebraic_double>("algebraic_double", "algebraic_double(x) -> float", sb::arg("x"));
  m.def<&complex_algebraic_roots>("complex_algebraic_roots", "complex_algebraic_roots(ring, a) -> list", sb::arg("ring"),
                                  sb::arg("a"));
  m.def<&complex_algebraic_op>("complex_algebraic_op", "complex_algebraic_op(name, x, y) -> complex algebraic",
                               sb::arg("name"), sb::arg("x"), sb::arg("y"));
  m.def<&complex_algebraic_part>("complex_algebraic_part", "complex_algebraic_part(x, imaginary) -> algebraic",
                                 sb::arg("x"), sb::arg("imaginary"));
  m.def<&complex_algebraic_ball>("complex_algebraic_ball", "complex_algebraic_ball(x, precision) -> (ball, ball)",
                                 sb::arg("x"), sb::arg("precision"));
  m.def<&complex_algebraic_text>("complex_algebraic_text", "complex_algebraic_text(x, digits) -> str", sb::arg("x"),
                                 sb::arg("digits"));
  m.def<&complex_algebraic_doubles>("complex_algebraic_doubles", "complex_algebraic_doubles(x) -> (float, float)",
                                    sb::arg("x"));
  m.def<&complex_algebraic_is_real>("complex_algebraic_is_real", "complex_algebraic_is_real(x) -> bool", sb::arg("x"));
  m.def<&poly_real_roots>("poly_real_roots", "poly_real_roots(ring, a, precision) -> list", sb::arg("ring"),
                          sb::arg("a"), sb::arg("precision"));
  m.def<&poly_complex_roots>("poly_complex_roots", "poly_complex_roots(ring, a, precision) -> list",
                             sb::arg("ring"), sb::arg("a"), sb::arg("precision"));
  m.def<&mpoly_mul>("mpoly_mul", "mpoly_mul(ring, modulus, variables, a, b) -> list", sb::arg("ring"),
                    sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("b"));
  m.def<&mpoly_divide>("mpoly_divide", "mpoly_divide(ring, modulus, variables, a, b) -> list | None",
                       sb::arg("ring"), sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("b"));
  m.def<&mpoly_gcd>("mpoly_gcd", "mpoly_gcd(ring, modulus, variables, a, b) -> list", sb::arg("ring"),
                    sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("b"));
  m.def<&mpoly_factor>("mpoly_factor", "mpoly_factor(ring, modulus, variables, a) -> (unit, list)", sb::arg("ring"),
                       sb::arg("modulus"), sb::arg("variables"), sb::arg("a"));
  m.def<&mpoly_groebner>("mpoly_groebner", "mpoly_groebner(ring, modulus, variables, order, polys) -> list",
                         sb::arg("ring"), sb::arg("modulus"), sb::arg("variables"), sb::arg("order"), sb::arg("polys"));
  m.def<&mpoly_reduce>("mpoly_reduce", "mpoly_reduce(ring, modulus, variables, order, f, polys) -> list",
                       sb::arg("ring"), sb::arg("modulus"), sb::arg("variables"), sb::arg("order"), sb::arg("f"),
                       sb::arg("polys"));
  m.def<&mpoly_pow>("mpoly_pow", "mpoly_pow(ring, modulus, variables, a, e) -> list", sb::arg("ring"),
                    sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("e"));
  m.def<&mpoly_derivative>("mpoly_derivative", "mpoly_derivative(ring, modulus, variables, a, index) -> list",
                           sb::arg("ring"), sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("index"));
  m.def<&mpoly_evaluate>("mpoly_evaluate", "mpoly_evaluate(ring, modulus, variables, a, point) -> object",
                         sb::arg("ring"), sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("point"));
  m.def<&mpoly_text>("mpoly_text", "mpoly_text(ring, modulus, variables, a, names) -> str", sb::arg("ring"),
                     sb::arg("modulus"), sb::arg("variables"), sb::arg("a"), sb::arg("names"));
  m.def<&poly_is_irreducible>("poly_is_irreducible", "poly_is_irreducible(modulus, a) -> bool", sb::arg("modulus"),
                              sb::arg("a"));
  m.def<&mat_mul>("mat_mul", "mat_mul(ring, modulus, a, b) -> list[list]", sb::arg("ring"), sb::arg("modulus"),
                  sb::arg("a"), sb::arg("b"));
  m.def<&mat_det>("mat_det", "mat_det(ring, modulus, a)", sb::arg("ring"), sb::arg("modulus"), sb::arg("a"));
  m.def<&mat_rank>("mat_rank", "mat_rank(ring, modulus, a) -> int", sb::arg("ring"), sb::arg("modulus"),
                   sb::arg("a"));
  m.def<&mat_rref>("mat_rref", "mat_rref(ring, modulus, a) -> (list[list], list[int])", sb::arg("ring"),
                   sb::arg("modulus"), sb::arg("a"));
  m.def<&mat_kernel>("mat_kernel", "mat_kernel(ring, modulus, a) -> list[list]", sb::arg("ring"),
                     sb::arg("modulus"), sb::arg("a"));
  m.def<&mat_solve>("mat_solve", "mat_solve(ring, modulus, a, b) -> list[list]", sb::arg("ring"),
                    sb::arg("modulus"), sb::arg("a"), sb::arg("b"));
  m.def<&mat_charpoly>("mat_charpoly", "mat_charpoly(ring, modulus, a) -> list", sb::arg("ring"),
                       sb::arg("modulus"), sb::arg("a"));
  m.def<&mat_hermite>("mat_hermite", "mat_hermite(a, transform) -> list[list] | (list[list], list[list])",
                      sb::arg("a"), sb::arg("transform"));
  m.def<&mat_smith>("mat_smith", "mat_smith(a) -> list[list]", sb::arg("a"));
  m.def<&mat_lll>("mat_lll",
                  "mat_lll(a, numerator, denominator, transform, floating) -> list[list] | (list[list], list[list])",
                  sb::arg("a"), sb::arg("numerator"), sb::arg("denominator"), sb::arg("transform"), sb::arg("floating"));
  m.def<&real_op>("real_op", "real_op(name, precision, rounding, x, y) -> real", sb::arg("name"),
                  sb::arg("precision"), sb::arg("rounding"), sb::arg("x"), sb::arg("y"));
  m.def<&real_from_ratio>("real_from_ratio", "real_from_ratio(p, q, precision, rounding) -> real", sb::arg("p"),
                          sb::arg("q"), sb::arg("precision"), sb::arg("rounding"));
  m.def<&real_from_text>("real_from_text", "real_from_text(text, precision, rounding) -> real", sb::arg("text"),
                         sb::arg("precision"), sb::arg("rounding"));
  m.def<&real_to_text>("real_to_text", "real_to_text(x, digits, rounding) -> str", sb::arg("x"), sb::arg("digits"),
                       sb::arg("rounding"));
  m.def<&real_to_ratio>("real_to_ratio", "real_to_ratio(x) -> (int, int)", sb::arg("x"));
  m.def<&real_to_double>("real_to_double", "real_to_double(x) -> float", sb::arg("x"));
  m.def<&real_compare>("real_compare", "real_compare(x, y) -> int", sb::arg("x"), sb::arg("y"));
  m.def<&ball_op>("ball_op", "ball_op(name, precision, x, y) -> ball", sb::arg("name"), sb::arg("precision"),
                  sb::arg("x"), sb::arg("y"));
  m.def<&ball_from_ratio>("ball_from_ratio", "ball_from_ratio(p, q, precision) -> ball", sb::arg("p"), sb::arg("q"),
                          sb::arg("precision"));
  m.def<&ball_relation>("ball_relation", "ball_relation(name, x, y) -> bool", sb::arg("name"), sb::arg("x"),
                        sb::arg("y"));
  m.def<&discrete_log>("discrete_log", "discrete_log(a, base, n) -> int | None", sb::arg("a"), sb::arg("base"),
                       sb::arg("n"));
}
