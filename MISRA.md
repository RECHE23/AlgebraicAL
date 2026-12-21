# MISRA C++:2023 deviations

`make misra` runs clang-tidy with the **shared SciForge profile** (`lint/clang-tidy-misra` in SciForge), which covers
a material subset of MISRA C++:2023 through the cppcoreguidelines, cert, bugprone, hicpp and misc modules. The scope
is AlgebraicAL's own headers (`--header-filter='include/algebraical/.*'`; a synthetic translation unit includes
`<algebraical/algebraical.hpp>`); `make lint` runs clang-tidy over the tests as well, with this repository's `.clang-tidy`.
The profile's deviations, the checks left disabled because they conflict with idiomatic header-library choices,
apply to AlgebraicAL as to the rest of the ecosystem and are documented in SciForge's own MISRA notes.

AlgebraicAL disables no further check. Its constexpr contract (docs/design.md) already keeps out much of what MISRA
restricts: no `reinterpret_cast`, no `goto`, no `static` or `thread_local` state, no virtual dispatch, no dynamic
memory outside the standard containers, no uninitialised locals. The one language extension it uses,
`unsigned __int128` where GCC and Clang offer it, is marked `__extension__` and has a portable form beside it that
every compiler builds and the tests compare with it.

A suppression, where one is unavoidable, is a `NOLINT` naming its check and its reason on the line, and is listed
here by family with why it is suppressed rather than rewritten.

- **`google-explicit-constructor`, `hicpp-explicit-conversions`** (`integer`'s constructor from a built-in integer):
  an arbitrary-precision integer is a number type, and `x + 1`, `x < 0` must read as they do with a built-in one.
  The conversion is exact and cannot narrow.
- **`performance-unnecessary-copy-initialization`** (`matrix` and `polynomial`'s `operator*=` by a scalar): the
  scalar may be an entry of the matrix or a coefficient of the polynomial (`m *= m(0, 0)`), which the loop changes;
  the copy is read instead.
- **`modernize-use-equals-default`, `readability-redundant-member-init`** (`limb_buffer`'s default constructor):
  MSVC's constant evaluation reads the default member initialisers of a defaulted constructor as uninitialised, so
  the constructor spells them out.
- **`performance-unnecessary-value-param`** (the Python extension's `tuple_of`): its arguments are prvalues of a type
  that owns a reference and cannot be moved, so taking them by value is what passes their ownership.
- **`clang-analyzer-core.DivideZero`** (`reciprocal_2by1`): the divisor has its top bit set by the function's
  precondition, which every caller establishes by normalising it. The analyzer cannot follow the shift that does so
  across the call.
