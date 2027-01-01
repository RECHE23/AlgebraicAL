# Releasing AlgebraicAL

`make release` (SciForge's `make/release.mk`) computes the next calendar version `YYYY.M.PATCH` (the patch resets
each month, the first release of a month is `.0`), bumps it in `pyproject.toml`, `python/algebraical/__init__.py` and
`include/algebraical/version.hpp` (`make release-bump`), moves the CHANGELOG's `## Unreleased` section under that
version, then commits, tags and pushes from a clean `main`; `make release DRY_RUN=1` shows what it would do. Pushing
the tag drives `release.yml`: it builds the abi3 wheels (cp311: Linux both libcs and architectures, macOS, Windows),
the free-threaded ones (cp314t, cp315t) and the sdist, publishes `scilang-algebraical` to PyPI through Trusted
Publishing (OIDC, no stored secret) in the `pypi` environment, which waits for the maintainer's approval, then
creates the GitHub release with the wheels and the sdist as its assets.

## Verification tiers

The checks run in three tiers, through SciForge's shared `make/quality.mk` (the sibling `../sciforge` checkout):
`make check-commit` before each commit (format, the layering, versions, each header alone, the documentation, the
coverage at 100 % of lines, functions, regions and branches), `make check-push` before each push (that, then the
workflows, MISRA, lint, the compile-time evaluation, GCC 14, a small stack, the sanitizers, the Python suite and the
comparative fuzzing) and `make check-release` before a release (both, then the long fuzzing). A release goes out from a commit whose tiers are
green locally and whose CI is green.

## Versions and breaking changes

Versions are calendar-based, `YYYY.M.PATCH`. A change that can break a user's code or the results it depends on (a
removed or renamed function, a changed signature, default or exception, a different answer for the same input) is
listed under a **Breaking** heading of its release's CHANGELOG entry, and is held for the first release of a month
(`YYYY.M.0`), so that the releases within a month only add, speed up and fix. An exact result never changes but to
fix it; an enclosure (a ball, an interval, an isolating interval of a root) may tighten, and a midpoint move within
its radius, noted under **Changed**.

The library is Pre-Alpha (PyPI's `Development Status :: 2 - Pre-Alpha`): the policy holds, but the surface below
still grows, and a breaking change is announced in the CHANGELOG's `## Unreleased` section only, not yet a month
ahead with a deprecation.

## Release cadence

A finished batch goes out once its tiers and CI are green: a correctness fix, an addition or a speed-up, from `main`
as it is, its CHANGELOG entry saying what changed and why. Releases follow the work, several a day when several
batches finish, none when none does; a correctness fix goes out first, alone if need be. Only a breaking change
waits, under **Breaking** in `## Unreleased`, for the first release of the next month.

## Stable surface

What the policy above protects, and what it does not:

- **Stable — C++.** Every name in namespace `algebraical` that `<algebraical/algebraical.hpp>` brings in (the
  integers, rationals, residues and finite fields, number theory, polynomials dense and sparse with their
  factorisations, Gröbner bases and roots, the algebraic numbers, the matrices and their normal forms, the binary
  floats, their functions and balls, `stop_flag` and the exceptions), with its signature, its defaults, its
  exceptions and the meaning of its answer; and the `ALGEBRAICAL_VERSION_*` macros of `<algebraical/version.hpp>`.
- **Stable — Python.** Every name in `algebraical.__all__` and in each module's `__all__`, with its signature and
  the exceptions its docstring names.
- **Internal.** The namespaces named `detail`, the other `ALGEBRAICAL_*` macros, the extension `_algebraical`, and
  the layout of the headers within a layer (include a layer's header or `<algebraical/algebraical.hpp>`).
- **The answers.** Exact results are exact on every build and thread count. A correctly rounded `bigfloat` result
  is the same bits everywhere; an enclosure holds its exact value everywhere, its width a matter of the release.

## Correctness record

The day of the last correctness finding (a wrong answer, a crash, or a broken guarantee such as an enclosure that
misses its value) in a released version, and the release that fixed it. The library is called mature once six weeks
have passed without one, six weekly long fuzzing campaigns green (`.github/workflows/fuzz-long.yml`) beside the
comparative fuzzing of every push.

| Last finding | What | Fixed in |
| --- | --- | --- |
| 2026-12-31 | On 32-bit builds, GCDs, factorisations and the real functions cut exponents, degrees, multiplicities and shifts from 2^32 on to 32 bits: 1 for the GCD of `x^(2^32) - 1` and `x - 1` modulo 7, `x - 1` alone for the factors of `x^(2^32 + 1) - 1`, the multiplicity 0 for `x^(2^32)`, a ball that does not hold `real.digamma` of `2^(2^33)` | 2027.1.0 |
| 2026-12-29 | `rational::to_double` and `bigfloat::to_double` returned 0 for normal values below about 2^-970 under the processor's flush-to-zero or denormals-are-zero mode | 2027.1.0 |
| 2026-12-27 | The multivariate GCD modulo a composite gave wrong answers, silently (1 for 2 and 4 modulo 6); a moved-from `fq_field` or `fq` wrote past its storage | 2026.12.21 |
