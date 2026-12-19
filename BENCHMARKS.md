# Benchmarks

`make bench` builds `benchmarks/bench_integer.cpp` and reports each case's median, interquartile range and minimum
(`tools/bench_report.py`). Benchmarks inform; they never gate. The native head-to-head against GMP,
Boost.Multiprecision and FLINT is planned. Until then, the reference below is CPython 3.14's `int` (30-bit digits,
Karatsuba multiplication, schoolbook division, Lehmer GCD), timed by `timeit` on the same operand sizes.

## Integer layer against CPython

One run on the development workstation (Ryzen, Linux, GCC 15 `-O3` via CMake's Release, 2026-12-19); operands are
random, of n 64-bit limbs, the dividend of 2n. Medians.

| n limbs | mul | CPython | div 2n / n | CPython | gcd | CPython | to decimal | CPython |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.35 µs | 1.2 µs | 0.74 µs | 2.1 µs | 4.9 µs | 4.9 µs | 1.6 µs | 1.6 µs |
| 64 | 4.3 µs | 15.1 µs | 7.9 µs | 24.3 µs | 33.5 µs | 34 µs | 11.0 µs | 19.3 µs |
| 256 | 42 µs | 137 µs | 107 µs | 283 µs | 305 µs | 354 µs | 126 µs | 288 µs |
| 1024 | 401 µs | 1.24 ms | 1.69 ms | 2.58 ms | 3.87 ms | 5.0 ms | 1.82 ms | 2.26 ms |
| 4096 | 3.87 ms | 11.5 ms | 28.4 ms | 22.9 ms | 61.7 ms | 73 ms | — | — |

`factorial(10000)`: 1.10 ms (CPython's `math.factorial`: 2.43 ms).

What the table says:

- **Products** are about three times CPython's speed at every size (64-bit limbs, Karatsuba from 32 limbs).
- **Division** leads up to 1024 limbs, then falls behind: both are quadratic, and past the cache the schoolbook loop
  costs more. Newton or divide-and-conquer division is the remedy.
- **GCD** matches CPython's at 16 and 64 limbs and leads beyond (1.6 times at 4096). Each Lehmer matrix, found from
  62 leading bits with one division per step, is applied in one pass over both remainders, each new limb accumulated
  in one 128-bit sum. A matrix gains 29 bits, so half-GCD (subquadratic) is the next step; at small sizes, the
  scalar steps (28 cycles each) dominate.
- **Conversion to decimal** is quadratic (repeated division by 10^19); the subquadratic, divide-and-conquer
  conversion is planned.
