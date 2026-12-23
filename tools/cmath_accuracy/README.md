# Accuracy programs for the cmath functions

These programs check the results and the error bounds of the fixed-point code in `include/boost/decimal/detail/cmath`.
The tests and the CI do not build them.

A first try computes a function in few words and rounds the result only when an error bound keeps it away from a rounding boundary.
Else a more precise path computes the result again.
Thus a bound that is too small gives a wrong result, and a bound that is too large only costs time.
These programs show the measured error and the rounded results, so that you can compare them with each bound after a change.

## Build

The C++ programs need GCC 9 or Clang 9, or a later version, with C++17, and `zeta_error`, `ellint_error` and `rounding_grid` also need MPFR 4.1 or later and GMP.
`zeta_fit.py`, `erfc_fit.py`, `lgamma_roots.py` and `near_ties.py` need Python 3 and mpmath.
Run these commands from the root of the repository:

```sh
g++ -std=c++17 -O2 -Iinclude tools/cmath_accuracy/rounding_grid.cpp -lmpfr -lgmp -o rounding_grid
g++ -std=c++17 -O2 -Iinclude tools/cmath_accuracy/zeta_error.cpp -lmpfr -lgmp -o zeta_error
g++ -std=c++17 -O2 -Iinclude tools/cmath_accuracy/ellint_error.cpp -lmpfr -lgmp -o ellint_error
g++ -std=c++17 -O2 -Iinclude tools/cmath_accuracy/erf_error.cpp -o erf_error
g++ -std=c++17 -O2 -Iinclude tools/cmath_accuracy/exp_error.cpp -o exp_error
```

The checks of the error bounds use a marked copy of the headers, in a directory that does not exist yet.
Build them with these commands:

```sh
python3 tools/cmath_accuracy/bound_mutate.py include marked
g++ -std=c++17 -O2 -Imarked -Itools/cmath_accuracy tools/cmath_accuracy/bound_mutants.cpp -o bound_mutants
g++ -std=c++17 -O2 -DBOUND_MARGIN -Imarked -Itools/cmath_accuracy tools/cmath_accuracy/rounding_grid.cpp -lmpfr -lgmp -o bound_margin
```

## Programs

`rounding_grid <type> <part>` compares the results with MPFR in all five rounding modes.
The type is `d32`, `d64`, `d128`, `f32`, `f64` or `f128`.
Each line gives a function, the number of checks and the number of wrong results.
The program returns 0 only if it finds no wrong result.
If `GRID_STRICT` is set, an inconclusive result also gives the status 1.
The parts are:

- `main`: a grid of short and long significands over a range of exponents.
- `short`: each 16th argument of the grids of `main`, as a fast check of the comparison and of the records.
- `exact`: arguments with exact results and ties, for `pow`, `hypot`, `exp2`, `log2`, `log10`, `tgamma`, `beta` and `atan2`.
- `near`: arguments next to the hard points of each function, such as multiples of pi/2, poles, zeros and overflow thresholds.
- `ext`: arguments and results next to the smallest and the largest values of the type.
- `ell`: `ellint_1`, `ellint_2` and `comp_ellint_2`.
- `assoc`: `assoc_laguerre` and `assoc_legendre`.
- `self`: wrong and right results for the checker itself, next to 0, the overflow threshold and a power of ten. For a fast type, it has only results that are out of the range.
- `list <file>`: the inputs in a file, with a line `function|a|b|mode` for each input. The second argument is `0e0` for a function of one argument.
A line counts as wrong if the type cannot hold an argument exactly, for example an argument with too many digits, or if a function of one argument has another second argument.
The list has no polynomials. A `beta` line for decimal128_t with a tiny or a huge argument can take more than a minute.

A result of zero must have the sign of the MPFR reference, except at a root of a polynomial, which has no sign.
At the pole `riemann_zeta(1)`, MPFR gives infinity, and a result counts as right only if it is NaN, which the library documents.
The part `list` prints each input with its result, and the mark `wrong` if MPFR does not agree.
The part `list` gives MPFR the precision to hold a large argument exactly. Next to a rounding boundary, it doubles the precision up to 60000 bits, or takes the sign of the MPFR rounding error.
For an argument that binary does not hold exactly, that sign comes from the ends of its binary interval, in the grids and in the part `list`. This is true only for a function that is monotonic there, so `sin`, `cos`, `tan`, `tgamma`, `lgamma` and `riemann_zeta` for x up to -2.7 take more bits.
An argument in a record and in the part `list` is a number, or `nan`, `inf` or `-inf`.
If `GRID_REC` names a file, the program writes each result that the comparison accepts to that file as `name|arguments|mode|result`.
If the file does not open, does not get all records, or is the file of the part `list`, the exit status is not 0.
A wrong result, a result of a fast type that has no comparison, and the results of the part `self` get no record.
A result is inconclusive if the reference stays on a rounding boundary at the largest precision and the sign of its error is not known.
For `beta` with an argument from 10^15 on, the reference is a series with an error of its own, so a result within that error of a boundary is also inconclusive.
The result is wrong only if it is wrong for a value on the boundary and for values on each side of it, and the result gets no record.
The program prints the first 8 of these results, and the part `list` marks each of them `inconclusive`.
Integer arithmetic finds an exact value on a boundary for `log10`, `sqrt`, `cbrt` and `hypot`.
It also finds one for `pow` with `x` equal to 1 or an exponent `P/Q`, where `|P|` is at most 10000 and `Q` is at most 1000, for `beta` with an integer argument from 1 to 64, and for `ellint_1` and `ellint_2` with `k` equal to 0.
Then the result is not inconclusive.
A reference above two times the largest value of the type is not on a boundary, and only the overflow rules apply.
For an infinite result, the overflow threshold is a boundary of the largest value, so the precision of the reference goes up next to it as next to other boundaries.
For the fast types, an overflow result has the same check as for the other types.
A fast type has no subnormal results, so a result below the smallest normal value must be at most that value, and no rounding check follows.
The last line gives the number of inconclusive results, and the number of results of a fast type that have no rounding check.

`zeta_fit.py` prints the tables of `impl/riemann_zeta_impl.hpp` and the error of each interval.

`erfc_fit.py <type>` prints the table of `erfc` for the type (`d32`, `d64` or `d128`) in `impl/fixed_point_tables.hpp`, and the degree of each interval.
Each interval gets the Chebyshev interpolation of the lowest degree whose relative error on 201 points is below the limit of the type in the program.
With `--float` as a second argument for `d64` or `d128`, it prints the bodies of `erf_float_mant_for` and `erf_float_table_for` in `erf.hpp` instead, which come from that table.

`lgamma_roots.py` prints the tables of the roots of `lgamma` in `impl/fixed_point_tables.hpp`, from roots with 130 digits.
With `--check <fixed_point_tables.hpp>`, it compares the tables with that file, and the status is 1 if they differ.

`near_ties.py <digits> <count> <seed>` writes a file `near_<case>.txt` for each case, for the part `list` of `rounding_grid`.
The cases are the functions that are a constant plus a small term, for example `acos(x)` next to pi/2 for a small x.
There the arguments that are next to each other give results that are very close, so a result can be much nearer to a rounding boundary than a random argument gives.
Each line has an argument that the program solved for a rounding boundary and then rounded to the digits of the type.
The ranges of the arguments are those of 34 digits, and fewer digits take a part of each range in proportion.

`zeta_error <n>` prints the largest error of the first try of `riemann_zeta` for x > 0, against MPFR, and the largest ratio of the error to the bound, each with its input.

`ellint_error <n>` prints the largest error of the one-word first try of `comp_ellint_1` and `comp_ellint_2`, against an AGM (arithmetic-geometric mean) in MPFR.
It also prints the largest ratio of that error to the bound in the library, each with its input.

`erf_error <count> <seed> <lo> <hi>` compares the two-word and three-word digits of `erf` and `erfc` for decimal128_t.
Where the two digits have exponents one apart, the difference is in units of the smaller exponent, as in `test_first_try_bounds`.
The range is within 1 to 120, where the code computes the digits. A case without a comparison is `unmeasured`.
The status is 1 if no case has a comparison, or if two exponents are more than one apart.

`exp_error <n>` compares the one-word digits of the first try of `exp`, `exp2`, `sinh` and `cosh` for decimal64_t with the three-word digits.

`bound_mutate.py <include> <new directory>` copies the headers and marks each check of an error bound as a site.
The file `sites.txt` in the new directory gives the number, the file and line, and the function of each site.
The program compares the file, the function and the check of each site with `bound_sites.txt` in this directory, and stops where they differ.
A call that moves to another function, or that the program no longer finds, thus does not change the sites without a message.
If the change of the sites is correct, run the program again with `--update` as a third argument, which writes `bound_sites.txt`.
If the program stops, it does not make the new directory.
The program stops if a check in its list has no site, or if the headers do not have a text that it replaces.

`bound_mutants <type> replay <record>...` reads the files that `GRID_REC` writes.
A file that it cannot read, a line that is not a record, and a run with no record are failures.
A record of a function that the program does not know is not a record. A name can have only the suffix `_x`, `_n` or `_large` of a grid after the name of a function.
It runs each record again with each bound divided by 2, 4 and 16, and with the check removed, only where the site was next to a rounding boundary.
For each site, it prints the number of results that change.
The first line must show that no result differs without a cut, else the records do not match the headers.
MPFR checked the records, so a changed result is a wrong result.

For a fast check of the comparison and the replay, run these commands for each type:

```sh
GRID_STRICT=1 GRID_REC=short.rec ./rounding_grid d64 short
./bound_mutants d64 replay short.rec
```

Both commands must give the status 0.

`bound_mutants <type> hunt <range> <seconds> <seed>` runs random inputs in place of the records.
`bound_mutants <type> self` checks the marks of the two checks that depend on the rounding mode.
The ranges of `hunt` are in `bound_mutants.cpp`, and `beta_large` is the range for one argument above 10^15.
For each input and rounding mode that a cut changes, the program prints `site|cut|range|a|b|mode|new result|result`.
It prints the number of inputs for each site to the standard error stream.
Fields 3 to 6 of these lines are a file for the part `list` of `rounding_grid`, which checks the results against MPFR.

`bound_margin <type> <part>` is `rounding_grid` with a measure of each bound.
If `MARGIN_OUT` names a file, the program writes `site checks skipped ratio function arguments` to that file for each site.
If the file does not open, does not get all lines, or is the list or the file of `GRID_REC`, the exit status is not 0.
The ratio is the largest error of the digits, divided by the bound of the site.
The program finds the power of 10 between the digits and the exact value from their ratio, and skips a check where the digits are more than 10^-5 away from the exact value at that power.
Such a check is of another value, such as a part of the function, or of digits that are far from the result.
Where the program skipped each check of a site, the ratio is `unmeasured`, not 0.
At the start, the program checks this with two made checks, and stops with the status 2 if the result is not correct.
A ratio above 1 means that the bound is too small at those arguments only for a site that checks the digits of the result.
A site that checks a part of the function, such as an intermediate sum within 10^-5 of the result, can have a ratio above 1 with a correct bound, because the program compares that part with the exact result.
For such a site, `bound_mutants` gives the measure: a bound that is too small changes a result there.
The checks of `poly_try`, `fx_near_rounding` and `fx_boundary_near` with a fraction have a bound below one unit of the digits, so their sites are `unmeasured`.

## Limits

These programs measure errors at sample points, so they do not prove a bound.
A ratio below 1 from `bound_margin` is true only for the arguments of the grid, and a site that `bound_mutants` does not change can still need its bound.
The sweep of the polynomials for all n below 128 is not here.

## Stack use

The documentation gives a static estimate of the stack that a cmath function needs.
It is the largest value of `stack_use.py` for the six decimal types, rounded up:

```sh
g++ -std=c++17 -O2 -DTYPE=decimal128_t -Iinclude -fcallgraph-info=su tools/cmath_accuracy/stack_use.cpp -o stack_use
python3 tools/cmath_accuracy/stack_use.py stack_use stack_use.ci
```

The script needs GCC 10 or later and a program for x86-64, and it stops for another target.
The program and the call graph must come from the same build.
The script compares only the symbols of their functions `root_<name>`. It rejects the call graph of another decimal type, but it does not find an old one of the same type.
It adds the frames of GCC along the deepest call path of each function, so it needs no inputs and includes the rare exact steps.
A tail call takes the place of its caller.
The constructor from a coefficient and an exponent can call itself once, directly or through one `pack_in_range` of the same type, and the script counts that call.
A function with another recursion, a call through a pointer, a frame without a limit, or a call of a function that is not in the graph is `unknown`, and the status is then 1.
The last line gives the functions outside of the program, such as those of the C library and of libgcc, which the values do not include.
`stack_use.py self` checks the script with small call graphs.

`stack_use.cpp` has the functions of `<cmath>` and the integer overloads of `pow` and `riemann_zeta`.
Except for `nexttoward`, it leaves out the calls with two different decimal types. It also leaves out the classification and comparison functions, `nan`, and the functions that only decimal types have, except `frexp10`.
