# Security Policy

## Supported versions

AlgebraicAL ships under CalVer (`YYYY.M.PATCH`). Only the **most recent release** receives fixes; older releases do not.

| Version | Supported |
| --- | --- |
| latest release | ✅ |
| older releases | ❌ |

## Reporting a vulnerability

Please report security issues privately through GitHub's
**[Report a vulnerability](https://github.com/RECHE23/AlgebraicAL/security/advisories/new)** (private vulnerability
reporting). Do **not** open a public issue for a security report.

## Threat model

AlgebraicAL is a header-only C++20 library for exact and algebraic computation. Its inputs are numbers (and, in the
later layers, polynomials and matrices), given in memory or parsed from text.

**Malformed input.** A parser or a function given input it cannot accept (text that is not a number, a division by
zero, a root of a negative number, a value outside a target type) throws `std::invalid_argument`,
`std::domain_error`, `std::out_of_range` or `std::length_error`; it never reads or writes out of bounds. A crash, an out-of-bounds access or undefined behaviour
on any input is in scope. The suite runs under AddressSanitizer and UndefinedBehaviorSanitizer, and the fuzz
campaigns feed random and adversarial instances to sanitized drivers.

**Work.** Exact arithmetic costs grow with the size of the numbers, and some operations grow numbers fast: `pow`,
`factorial` and `binomial` produce results far larger than their arguments, and a multiplication or a division of
huge operands takes time superlinear in their size. Bound the sizes and exponents you accept from untrusted callers
by the time and memory you can spend. `pow` refuses a result past what a vector can hold (`std::length_error`) rather
than attempting it. Time or memory past what the operands justify is in scope.

**Wrong answers.** A wrong result is a bug, and a serious one where it is relied on for a decision (a modular inverse,
a primality verdict, a factorisation); please report it as one, with the operands.

**Determinism.** Every result is a pure function of the input (and of the seed, for the randomised algorithms): the
library keeps no global state and starts no thread, so concurrent calls on distinct objects are safe. The library
makes no promise of constant time: its running time depends on its operands, so it is not suited to cryptographic
secrets.
