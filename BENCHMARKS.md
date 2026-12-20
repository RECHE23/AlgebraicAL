# Benchmarks

`make bench` builds `benchmarks/bench_integer.cpp` and reports each case's median, interquartile range and minimum
(`tools/bench_report.py`). Benchmarks inform; they never gate. The native head-to-head against GMP,
Boost.Multiprecision and FLINT is planned. Until then, the reference below is CPython 3.14's `int` (30-bit digits,
Karatsuba multiplication, schoolbook division, Lehmer GCD), timed by `timeit` on the same operand sizes.

## Integer layer against CPython

One run on the development workstation (Ryzen 5 2600, Linux, GCC 15 `-O3` via CMake's Release, 2026-12-19); operands are
random, of n 64-bit limbs, the dividend of 2n. Medians.

| n limbs | mul | CPython | div 2n / n | CPython | gcd | CPython | to decimal | CPython | from decimal | CPython |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.35 µs | 1.2 µs | 0.74 µs | 2.1 µs | 4.9 µs | 4.9 µs | 1.7 µs | 1.5 µs | 0.75 µs | 1.0 µs |
| 64 | 4.5 µs | 15.1 µs | 7.9 µs | 24.3 µs | 33.5 µs | 34 µs | 11.3 µs | 18.4 µs | 5.1 µs | 8.3 µs |
| 256 | 45 µs | 137 µs | 103 µs | 283 µs | 305 µs | 354 µs | 117 µs | 277 µs | 54 µs | 105 µs |
| 1024 | 422 µs | 1.24 ms | 836 µs | 2.58 ms | 3.87 ms | 5.0 ms | 1.02 ms | 2.15 ms | 481 µs | 1.05 ms |
| 4096 | 2.5 ms | 11.5 ms | 5.7 ms | 22.9 ms | 52.7 ms | 73 ms | 8.9 ms | 20.0 ms | 4.2 ms | 9.8 ms |

`factorial(10000)`: 0.91 ms (CPython's `math.factorial`: 2.43 ms).

What the table says:

- **Products** are three to four times CPython's speed at every size: 64-bit limbs, Karatsuba from 32 limbs and
  Toom-3 (evaluated at 0, ±1, 2, ∞, interpolated by Bodrato's sequence) from 128.
- **Division** leads at every size, by four times at 4096 limbs: Knuth's algorithm D below 32 limbs of divisor or
  quotient, division by halves (as GMP's divide-and-conquer division) beyond, whose cost is a product's times a
  logarithm. CPython 3.12 and later also divide huge integers by halves (`_pylong`), in Python.
- **GCD** matches CPython's at 16 and 64 limbs and leads beyond (1.4 times at 4096). Each Lehmer matrix, found from
  62 leading bits with one division per step, is applied in one pass over both remainders, each new limb accumulated
  in one 128-bit sum. A matrix gains 29 bits, so half-GCD (subquadratic) is the next step; at small sizes, the
  scalar steps (28 cycles each) dominate.
- **Conversion to and from decimal** leads from 64 limbs, by about two times at large sizes: by chunks of 19 digits
  while short, then by halves, dividing by (or multiplying by) the powers 10^(19·2^i), whose cost is that of the
  division (or the product) times a logarithm.
