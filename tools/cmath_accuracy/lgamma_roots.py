#!/usr/bin/env python3
# Copyright 2026 Shen-Ta Hsieh
# Distributed under the Boost Software License, Version 1.0.
# https://www.boost.org/LICENSE_1_0.txt
#
# Prints the tables lgamma_root_sig, lgamma_root_k10, lgamma_root, lgamma_root_mid and lgamma_root_tail of
# impl/fixed_point_tables.hpp, or compares them with that file. Needs mpmath.
# Usage: lgamma_roots.py > tables.txt, or lgamma_roots.py --check <fixed_point_tables.hpp>
#
# The roots r are the first 41 below -2, with one root on each side of the middle of (-n - 1, -n). For |r| =
# (c + g) 10^e, with e = -33 below 10 and -32 above, and d = ||x| - |r||, gamma_root takes |lgamma(x)| = v S(v) for
# v = 4 d 10^-(k10 + e). The coefficients of S are |lgamma^(j + 1)(r)| / (j + 1)! (10^(k10 + e) / 4)^(j + 1), and k10
# puts the first one in [0.06, 0.6).

import re
import sys
from mpmath import mp, mpf, factorial, floor, gamma, log, nint, psi

mp.dps = 130
COUNT = 41
MASK = 2 ** 64 - 1


def bisect(low, high):
    """The root of ln|gamma| between low and high, where it changes its sign once."""
    f_low = log(abs(gamma(low))) > 0
    for _ in range(400):
        middle = (low + high) / 2
        if (log(abs(gamma(middle))) > 0) == f_low:
            low = middle
        else:
            high = middle
    return (low + high) / 2


def least(n):
    """The place of the least |gamma| in (-n - 1, -n), which is the root of psi there."""
    low, high = -n - 1 + mpf(10) ** -30, -n - mpf(10) ** -30
    for _ in range(400):
        middle = (low + high) / 2
        if psi(0, middle) < 0:
            low = middle
        else:
            high = middle
    return low


def roots():
    found = []
    n = 2
    while len(found) < COUNT:
        middle = least(n)
        tiny = mpf(10) ** -60
        found += [bisect(middle, mpf(-n) - tiny), bisect(mpf(-n - 1) + tiny, middle)]
        n += 1
    return found[:COUNT]


def words(v, n):
    return [(v >> (64 * i)) & MASK for i in range(n)]


def tables():
    sig, k10, root, mid, tail = [], [], [], [], []
    for r in roots():
        e = -33 if -r < 10 else -32
        a = -r * mpf(10) ** -e
        c = int(floor(a))
        first = abs(psi(0, r)) / 4
        k = -e
        while first * mpf(10) ** (k + e) >= mpf(6) / 10:
            k -= 1
        while first * mpf(10) ** (k + e) < mpf(6) / 100:
            k += 1
        unit = mpf(10) ** (k + e) / 4
        s = [abs(psi(j, r)) / factorial(j + 1) * unit ** (j + 1) for j in range(7)]
        sig += reversed(words(c, 2))
        k10.append(k)
        for v in (a - c, s[0], s[1]):
            root += words(int(nint(v * mpf(2) ** 190)), 3)
        for v in s[2:4]:
            mid += words(int(nint(v * mpf(2) ** 126)), 2)
        tail += [int(nint(v * mpf(2) ** 62)) for v in s[4:]]
    return {'lgamma_root_sig': (sig, 2), 'lgamma_root_k10': (k10, COUNT), 'lgamma_root': (root, 3),
            'lgamma_root_mid': (mid, 2), 'lgamma_root_tail': (tail, 3)}


def check(path, made):
    text = open(path).read()
    failed = False
    for name, (values, _) in made.items():
        body = re.search(r'\b' + name + r'\[\d+\] =\s*\{(.*?)\};', text, re.S)
        have = [int(v, 0) for v in re.findall(r'0x[0-9A-F]+|\b\d+\b', re.sub(r'UINT64_C|uint128_t|int128', '', body.group(1)))] if body else []
        same = have == values
        failed = failed or not same
        print(name, len(values), 'same' if same else 'different')
    return 1 if failed else 0


def main():
    if len(sys.argv) not in (1, 3) or (len(sys.argv) == 3 and sys.argv[1] != '--check'):
        sys.exit('usage: lgamma_roots.py [--check <fixed_point_tables.hpp>]')
    made = tables()
    if len(sys.argv) == 3:
        sys.exit(check(sys.argv[2], made))
    for name, (values, row) in made.items():
        print(name)
        for i in range(0, len(values), row):
            print('    ' + ', '.join(str(v) if name.endswith('k10') else 'UINT64_C(0x%016X)' % v for v in values[i:i + row]))


if __name__ == '__main__':
    main()
