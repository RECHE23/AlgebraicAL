# Contributing to AlgebraicAL

AlgebraicAL is a header-only C++20 library for exact and algebraic computation, every algorithm `constexpr`; its abi3
Python binding is `scilang-algebraical` (module `algebraical`, sources in `python/`). [docs/design.md](docs/design.md) is its contract: the layers, the constexpr rules, the
conventions and the quality bar. A few practices keep its answers right and its gates honest.

## Building and testing

The library needs only a C++20 compiler. The test suite, the benchmarks, the binding and the lint tooling need
[SciForge](https://github.com/RECHE23/sciforge) checked out **as a sibling** (the test harness, the bench collector,
the binding substrate, the lint configuration and the shared `make/quality.mk`):

```
Projects/
  AlgebraicAL/     <- here
  sciforge/        <- git clone https://github.com/RECHE23/sciforge
```

The integer layer's fuzz campaign needs only CPython, whose `int` is its oracle. The later layers' oracles (SymPy,
python-flint, mpmath, gmpy2) go in a virtual environment at `.venv/`, which the Makefile uses when it exists:

```sh
python3 -m venv .venv && .venv/bin/pip install sympy python-flint mpmath gmpy2
```

Then, from `AlgebraicAL/`:

```sh
make check-commit   # before each commit: format, layers, version, each header alone, Doxygen, coverage at 100 % on every dimension
make check-push     # before each push: the above, workflows, pins, CI's Doxygen, MISRA, lint, the static_asserts under
                    # both compilers, the suite under GCC 14, on a 1 MiB stack and under ASan + UBSan, a short fuzzing
make check-release  # before a release: the above and the long fuzzing
```

`make help` lists the single steps. `TESTS='test_integer_*.cpp'` builds one layer's tests alone, and with
`COV_PATHS=include/algebraical/integer` measures that layer's coverage by its own tests.

## Adding to a layer

- **Everything `constexpr`**, within the storage docs/design.md allows (`std::vector`, `std::array`,
  `std::optional`…), no `static` locals, no `reinterpret_cast`, no virtual dispatch. A run-time fast path behind
  `std::is_constant_evaluated()` gives the same result as the portable path, and the tests compare them.
- **Tests** in `tests/test_<layer>_<topic>.cpp` (picked up by the build's glob): every line, function, region and
  branch of the headers, the errors included, and `static_assert`s that compute a non-trivial result during
  compilation, sized for the compilers' default limits (`make constexpr-check` runs them under Clang and GCC at -O0).
- **A fuzz driver and campaign**: `fuzz/<layer>_driver.cpp` reads operations on standard input and writes answers;
  `fuzz/<layer>.py --seed S --iterations N --driver PATH` compares it with an oracle, checks every certificate (Bézout's
  identity, a quotient and remainder that recompose the dividend, a factorisation into primes), and prints the seed
  and the instance of a disagreement. Operands sit on either side of every algorithm threshold.
  `make fuzz` builds every driver and runs every campaign.
- **The Python binding**: `python/src/_algebraical.cpp` on SciForge's binding substrate, the public modules in
  `python/algebraical/` (typed, `mypy --strict` clean), and their `unittest` suite in `python/tests/`, self-contained
  (no oracle needed). `make python` builds the extension in place, `make python-test` runs the suite; CI builds the
  cp311 abi3 wheels on every push and `release.yml` publishes them on a version tag.
- **Benchmarks**: `benchmarks/bench_<layer>.cpp` on `<sciforge/bench.hpp>` (`make bench`), and the integer layer
  against GMP, Boost and FLINT where installed (`make compete`). They inform; they never gate.

## Conventions the gates and the tests hold

- **A gate's green means the gate ran.** A new check is shown to fail once, with its subject broken on purpose,
  before it is trusted. A gate whose tool is missing says so and fails, or skips with a warning where CI is the
  backstop; it never passes silently.
- **An answer is checked, not only compared.** Where an algorithm returns a certificate, the tests and the fuzzers
  check the certificate itself.
- **Comments state constraints, not history.** Say why the code must be as it is (a bound, a compiler's behaviour, a
  measured cost); the history belongs in the commit message.
- **A change that can break code** is listed under **Breaking** in `CHANGELOG.md` and held for a month's first
  release ([RELEASING.md](RELEASING.md): the versions, the cadence, the stable surface and the correctness record).

## Reporting

Bugs and wrong answers: an issue with the input (or the seed and instance a fuzz campaign printed) and the expected
result. Security issues: see [SECURITY.md](SECURITY.md).
