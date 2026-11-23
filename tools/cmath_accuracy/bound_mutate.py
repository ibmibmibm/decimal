#!/usr/bin/env python3
# Copyright 2026 Shen-Ta Hsieh
# Distributed under the Boost Software License, Version 1.0.
# https://www.boost.org/LICENSE_1_0.txt
#
# Copies the headers and marks each check of an error bound, so that bound_mutants can cut each bound.
# See README.md in this directory.

import difflib
import os
import re
import shutil
import sys
import tempfile

CHECKS = ('fx_near_boundary fx_near_boundary_mode fx_try_round fx_try_round_mode fx_try_round_word fx_try_scale fx_try_scale1 fx_wide_try_round fx_try_scale2 '
          'trig_try_round trig_near_boundary trig_near_boundary_word pow_near_boundary beta_near_boundary gamma_near_boundary '
          'gamma_try_round ellint_near_boundary atan2_near_boundary fx_unsigned_try_round exp_near_boundary fx_near_rounding fx_boundary_near').split()
# These functions only pass a bound to another check, so the callers of them are the sites
WRAPPERS = re.compile(r'constexpr auto (fx_try_round_word|fx_near_boundary_mode|fx_try_scale|fx_try_scale1|fx_wide_try_round|fx_try_scale2|'
                      r'trig_try_round|trig_near_boundary|pow_near_boundary|gamma_try_round|fx_unsigned_try_round|exp_near_boundary|fx_boundary_near)\b')
CALL = re.compile(r'(?<![\w:])((?:\w+::)*(?:' + '|'.join(CHECKS) + r'))(<[^()]*?>)?\(')
FUNCTION = re.compile(r'\n(?:\w[^\n;]*?)?constexpr auto (\w+)|\n\s*auto (\w+)\(')


def closing(text, start, opening, closer):
    """The index of the bracket that closes the bracket at start."""
    depth = 0
    i = start
    while True:
        if text[i] == opening:
            depth += 1
        elif text[i] == closer:
            depth -= 1
            if depth == 0:
                return i
        i += 1


def wrapper_bodies(text):
    bodies = []
    for match in WRAPPERS.finditer(text):
        brace = text.find('{', match.end())
        semicolon = text.find(';', match.end())
        if semicolon == -1 or brace < semicolon:
            bodies.append((brace, closing(text, brace, '{', '}')))
    return bodies


def mark_file(path, name, sites):
    text = open(path).read()
    if not any(check in text for check in CHECKS):
        return
    bodies = wrapper_bodies(text)
    out = []
    pos = 0
    for match in CALL.finditer(text):
        before = text[text.rfind('\n', 0, match.start()) + 1:match.start()]
        if before.rstrip().endswith('auto') or before.lstrip().startswith('//'):
            continue
        if match.start() < pos or any(a <= match.start() <= b for a, b in bodies):
            continue
        end = closing(text, match.end() - 1, '(', ')') + 1
        site = len(sites) + 1
        out.append(text[pos:match.start()])
        out.append(f'(::boost_mut::set({site}), {text[match.start():end]})')
        functions = list(FUNCTION.finditer(text[:match.start()]))
        function = (functions[-1].group(1) or functions[-1].group(2)) if functions else '?'
        line = text.count('\n', 0, match.start()) + 1
        sites.append((site, f'{name}:{line}', function, match.group(1).split('::')[-1]))
        pos = end
    out.append(text[pos:])
    open(path, 'w').write(''.join(out))


def replace(root, name, old, new):
    path = os.path.join(root, name)
    text = open(path).read()
    if old not in text:
        sys.exit(f'{name} has no text "{old}"')
    open(path, 'w').write(text.replace(old, new, 1))


def main():
    update = sys.argv[3:] == ['--update']
    if len(sys.argv) != (4 if update else 3):
        sys.exit('usage: bound_mutate.py <include directory> <new directory> [--update]')
    include, output = sys.argv[1:3]
    if os.path.lexists(output):
        sys.exit(f'{output} exists')
    # The directory gets its name only when it is complete, so that a run that stops leaves nothing
    parent = os.path.dirname(os.path.abspath(output))
    with tempfile.TemporaryDirectory(prefix='bound_mutate_', dir=parent) as staging:
        tree = os.path.join(staging, 'include')
        shutil.copytree(include, tree)
        mark_tree(tree, update)
        os.rename(tree, output)


def mark_tree(output, update):
    root = os.path.join(output, 'boost/decimal/detail/cmath')
    sites = []
    for folder, _, files in sorted(os.walk(root)):
        for file in sorted(files):
            path = os.path.join(folder, file)
            mark_file(path, os.path.relpath(path, root), sites)

    for name, digits in (('atan2.hpp', 'digits'), ('pow.hpp', 'sig'), ('beta.hpp', 'digits'), ('impl/gamma_impl.hpp', 'digits'),
                         ('impl/fixed_point.hpp', 'sig')):
        replace(root, name, 'return r < w || r > m - w;', f'return ::boost_mut::near({digits}, r, w, m);')
    replace(root, 'impl/fixed_point.hpp', 'if (r < w || r > 5U * unit - w || e + k + 1 < etiny_v<T>)',
            'if (::boost_mut::near(sig, r, w, 5U * unit) || e + k + 1 < etiny_v<T>)')
    replace(root, 'impl/fixed_point.hpp', 'return r < w || r > mod[i] - w || (nearest && sig < pow10(static_cast<boost::int128::uint128_t>(36 + static_cast<int>(i))) + w);',
            'return ::boost_mut::near_decade(sig, r, w, mod[i], nearest, pow10(static_cast<boost::int128::uint128_t>(36 + static_cast<int>(i))));')
    replace(root, 'impl/fixed_point.hpp', 'if (r < w || r > 10U * unit - w || (nearest && sig < pow10(static_cast<std::uint64_t>(18)) + w) ||',
            'if (::boost_mut::near_decade(sig, r, w, 10U * unit, nearest, pow10(static_cast<std::uint64_t>(18))) ||')
    replace(root, 'impl/fixed_point.hpp', 'return (r == 0U && rest < w) || (r == m - 1U && rest > ~w);',
            'return ::boost_mut::near_rest(digits, r, m, rest, w);')
    replace(root, 'impl/fixed_point.hpp', 'if (r > w && r < m - w)', 'if (!::boost_mut::near_closed(sig, r, w, m))')
    replace(root, 'impl/trig_reduce.hpp', 'return r < w || r > m - w;', 'return ::boost_mut::near(v, r, w, m);')
    replace(root, 'impl/exp_impl.hpp', 'return rest < w || rest > unit - w;', 'return ::boost_mut::near(d, rest, w, unit);')
    replace(root, 'impl/trig_reduce.hpp',
            'return (r == 0U && dm.remainder < w) || (r == 499U && dm.remainder >= unit - w);',
            'return ::boost_mut::near_trig(v, r, dm.remainder, w, unit);')
    site = len(sites) + 1
    replace(root, 'impl/polynomial_impl.hpp', 'amb = units >= h || r <= units || r + units + 1U >= h;',
            f'::boost_mut::set({site}); amb = ::boost_mut::poly_ambiguous(out.d, units, h, r);')
    sites.append((site, 'impl/polynomial_impl.hpp', 'poly_digits', 'ambiguous'))
    site = len(sites) + 1
    replace(root, 'impl/polynomial_impl.hpp', 'if (((w.w[0] > eps && w.w[0] < ~eps) || e10 > hi10) && e10 + 1 >= lo10)',
            f'::boost_mut::set({site}); if ((!::boost_mut::poly_near(dd, w.w[0], eps) || e10 > hi10) && e10 + 1 >= lo10)')
    sites.append((site, 'impl/polynomial_impl.hpp', 'poly_try', 'near'))
    # The marked calls of ellint_near_boundary go to a new function that cuts the window of the check
    replace(root, 'impl/ellint_impl.hpp', 'constexpr auto ellint_near_boundary(', 'constexpr auto ellint_near_boundary_base(')
    replace(root, 'impl/ellint_impl.hpp', '\n// F or E for 0 < k <= 1 and phi > 0 in N words',
            '\nconstexpr auto ellint_near_boundary(const boost::int128::uint128_t& v, const int p, const unsigned bits) '
            'noexcept -> bool\n{\n    return ::boost_mut::near_bits(v, bits, [&v, p](const unsigned b) '
            '{ return ellint_near_boundary_base(v, p, b); });\n}\n\n// F or E for 0 < k <= 1 and phi > 0 in N words')
    replace(root, 'impl/fixed_point.hpp', '#include', '#include <bound_runtime.hpp>\n#include')

    # The site numbers are the indexes of the arrays of bound_runtime.hpp
    here = os.path.dirname(os.path.abspath(__file__))
    limit = int(re.search(r'max_sites \{(\d+)\}', open(os.path.join(here, 'bound_runtime.hpp')).read()).group(1))
    if len(sites) >= limit:
        sys.exit(f'{len(sites)} sites do not fit: raise max_sites in bound_runtime.hpp')
    for check in CHECKS:
        if not any(row[3] == check for row in sites):
            sys.exit(f'{check} has no site')
    # Each site by file, function and check, without the line: a call that moves to another function, or that the
    # patterns above no longer find, changes the list
    manifest = os.path.join(here, 'bound_sites.txt')
    found = [f'{row[1].split(":")[0]} {row[2]} {row[3]}\n' for row in sites]
    if update:
        open(manifest, 'w').writelines(found)
    known = open(manifest).readlines() if os.path.exists(manifest) else []
    if found != known:
        sys.stdout.writelines(difflib.unified_diff(known, found, 'bound_sites.txt', 'found'))
        sys.exit('the sites differ from bound_sites.txt: check the change, then run again with --update')
    with open(os.path.join(output, 'sites.txt'), 'w') as f:
        for row in sites:
            f.write(' '.join(str(cell) for cell in row) + '\n')
    print(len(sites), 'sites')


if __name__ == '__main__':
    main()
