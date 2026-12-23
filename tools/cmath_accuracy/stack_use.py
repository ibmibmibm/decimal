#!/usr/bin/env python3
# Copyright 2026 Shen-Ta Hsieh
# Distributed under the Boost Software License, Version 1.0.
# https://www.boost.org/LICENSE_1_0.txt
#
# stack_use.py <program> <call graph>: the most stack in bytes that each function root_<name> of a program for x86-64
# needs, from the .ci file of GCC -fcallgraph-info=su. stack_use.py self checks the script. See README.md in this directory.

import os
import re
import subprocess
import sys

# The constructor from a coefficient and an exponent calls itself once at most, with the exponent in the range, directly or
# through pack_in_range of the same type
CONSTRUCTOR = re.compile(r'_ZN5boost7decimal(\d+decimal\w+?_t)C[12]I.*construction_sign_wrapperE$')
PACK = re.compile(r'_ZN5boost7decimal6detail13pack_in_rangeINS0_(\d+decimal\w+?_t)E')


def bare(name):
    """The symbol of a node, without the file name that GCC puts before a local one"""
    return name.split(':', 1)[-1]


def is_retry(cycle):
    """True if the cycle is one constructor, or one constructor and one pack_in_range of its type"""
    # GCC can give one constructor two names, C1 and C2
    names = {name.replace('_tC1I', '_tC2I', 1) for name in cycle}
    makers = [match.group(1) for match in map(CONSTRUCTOR.search, names) if match]
    packs = [match.group(1) for match in map(PACK.search, names) if match]
    return len(makers) == 1 and len(names) == 1 + len(packs) and packs in ([], makers)


def root_name(symbol):
    """The <name> of a function root_<name>, or an empty string"""
    root = re.match(r'_Z(\d+)root_', symbol)
    return symbol[root.end():root.end() - len('root_') + int(root.group(1))] if root else ''


def whole(symbol):
    """The symbol of the function that has this cold part, which is a part of its node"""
    return re.sub(r'\.cold(\.\d+)?$', '', symbol)


def program_roots(symbols):
    """The symbols of the roots in the symbol table of the program"""
    names = {whole(line.split()[-1]) for line in symbols.splitlines() if ' F .text' in line}
    return {name for name in names if root_name(name)}


def tail_calls(code):
    """The pairs of a function and another one that it only jumps to, whose frame takes the place of the first one"""
    current, jumps, calls = '', set(), set()
    for line in code.splitlines():
        head = re.match(r'[0-9a-f]+ <(.*)>:$', line)
        if head:
            current = whole(head.group(1))
            continue
        step = re.search(r'\t(jmp|call) +[0-9a-f]+ <([^+>]*)>', line)
        if step and step.group(2) != current:
            (jumps if step.group(1) == 'jmp' else calls).add((current, step.group(2)))
    return jumps - calls


def stack_use(graph, tails):
    """The bytes for each root symbol, or the reason why there is no bound, and the functions outside of the program"""
    frames, targets, reasons, outside, aliases, known = {}, {}, {}, set(), set(), {}
    for name, label, shape in re.findall(r'node: \{ title: "([^"]*)" label: "((?:[^"\\]|\\.)*)"([^}]*)\}', graph):
        size = re.search(r'(\d+) bytes \(([^)]*)\)', label)
        frames[name] = int(size.group(1)) if size else 0
        if name == '__indirect_call':
            reasons[name] = 'a call through a pointer'
        elif size and size.group(2) == 'dynamic':
            reasons[name] = f'{bare(name)} has a frame without a limit'
        elif not size and 'ellipse' in shape:
            outside.add(name)
        elif not size and 'triangle' in shape:
            # Another name of a function, with an edge to it
            aliases.add(name)
        elif not size:
            reasons[name] = f'{bare(name)} has no size'
    for source, target in re.findall(r'edge: \{ sourcename: "([^"]*)" targetname: "([^"]*)"', graph):
        targets.setdefault(source, set()).add(target)
    for name in aliases - set(targets):
        reasons[name] = f'{bare(name)} is another name of no function'
    for name in set().union(*targets.values()) - set(frames):
        reasons[name] = f'{bare(name)} is not in the call graph'

    def reached(name):
        found, left = set(), [name]
        while left:
            new = targets.get(left.pop(), set()) - found
            found |= new
            left += new
        return found

    # The functions in a cycle with a constructor, which a path can have two times
    twice = set()
    for maker in filter(CONSTRUCTOR.search, frames):
        twice |= {name for name in reached(maker) if maker in reached(name)}

    def depth(name, path):
        """The bytes and the reason of no bound for name, after the functions of path"""
        if name in path:
            since = path[len(path) - path[::-1].index(name) - 1:]
            if not is_retry([bare(n) for n in since]):
                return 0, f'{bare(name)} is recursive'
            if path.count(name) == 2:
                return 0, ''
        if name in reasons:
            return 0, reasons[name]
        # No other function on the path changes the result
        key = (name, tuple(sorted(n for n in path if n in twice)))
        if key not in known:
            below, instead, why = 0, 0, ''
            for target in sorted(targets.get(name, ())):
                inner, reason = depth(target, path + (name,))
                why = why or reason
                if (bare(name), bare(target)) in tails:
                    instead = max(instead, inner)
                else:
                    below = max(below, inner)
            # The size of GCC includes the return address
            known[key] = max(frames.get(name, 0) + below, instead), why
        return known[key]

    roots = {}
    for name in frames:
        if root_name(bare(name)):
            roots[bare(name)] = depth(name, ())
    return roots, outside


def self_test():
    """Small graphs with the frames of GCC 16.2, and the bytes that their disassembly gives"""
    def node(name, size, kind='static'):
        return f'node: {{ title: "{name}" label: "{name}\\n{size} bytes ({kind})" }}\n'

    def edge(source, target):
        return f'edge: {{ sourcename: "{source}" targetname: "{target}" label: "" }}\n'

    maker = '_ZN5boost7decimal11decimal32_tC1IjiLb1EEET_T0_NS0_6detail25construction_sign_wrapperE'
    # maker is another name of body, as GCC writes it
    body = maker.replace('C1I', 'C2I')
    pack = '_ZN5boost7decimal6detail13pack_in_rangeINS0_11decimal32_tEjiEET_T0_T1_b'
    # Three cycles with a constructor that are not its retry: through a helper, through the pack_in_range of another type,
    # and through another constructor
    mixed, crossed, first, second = (maker.replace('IjiLb1', kind) for kind in ('IjlLb1', 'ImiLb1', 'IyiLb1', 'IyxLb1'))
    other = pack.replace('11decimal32_t', '11decimal64_t')
    code = ('0000 <_Z9root_taili>:\n 0:\tjmp    10 <_Z4leafi>\n0010 <_Z9root_bothi>:\n 10:\tjmp    10 <_Z4leafi>\n'
            '0020 <_Z9root_bothi.cold>:\n 20:\tcall   10 <_Z4leafi>\n')
    graph = (node('_Z4leafi', 144) + node('_Z3midi', 16) + node('_Z9root_calli', 16) + node('_Z9root_taili', 8) +
             node('_Z9root_bothi', 8) + node('_Z12root_recursei', 48) + node('_Z13root_indirectPFivE', 16) +
             node('_Z12root_dynamici', 16, 'dynamic') + node('_Z12root_outsidei', 24) + node('_Z9root_makei', 8) +
             node(body, 100) + node(pack, 10) + node(mixed, 100) + node('helper', 10) + node(crossed, 100) +
             node(other, 10) + node(first, 16) + node(second, 16) + node('_Z10root_pairsi', 16) +
             node('_Z11root_helperi', 8) + node('_Z10root_otheri', 8) + node('_Z12root_missingi', 16) +
             node('_Z10root_aliasi', 16) + 'node: { title: "alias" label: "alias" shape : triangle }\n'
             f'node: {{ title: "{maker}" label: "{maker}" shape : triangle }}\n'
             'node: { title: "__indirect_call" label: "Indirect Call Placeholder" shape : ellipse }\n'
             'node: { title: "memcpy" label: "memcpy" shape : ellipse }\n' +
             edge('_Z3midi', '_Z4leafi') + edge('_Z9root_calli', '_Z3midi') + edge('_Z9root_taili', '_Z4leafi') +
             edge('_Z9root_bothi', '_Z4leafi') + edge('_Z12root_recursei', '_Z12root_recursei') +
             edge('_Z13root_indirectPFivE', '__indirect_call') + edge('_Z12root_outsidei', 'memcpy') +
             edge('_Z9root_makei', pack) + edge(pack, maker) + edge(maker, body) + edge(body, pack) +
             edge('_Z11root_helperi', 'helper') + edge('helper', mixed) + edge(mixed, 'helper') +
             edge('_Z10root_otheri', other) + edge(other, crossed) + edge(crossed, other) +
             edge('_Z10root_pairsi', first) + edge(first, second) + edge(second, first) +
             edge('_Z12root_missingi', 'missing') + edge('_Z10root_aliasi', 'alias'))
    found, outside = stack_use(graph, tail_calls(code))
    roots = {root_name(symbol): value for symbol, value in found.items()}
    # root_make calls pack, then the constructor, and both once more
    want = {'call': 176, 'tail': 144, 'both': 152, 'outside': 24, 'make': 228}
    good = outside == {'memcpy'} and all(roots[name] == (size, '') for name, size in want.items())
    unknown = ('recurse', 'indirect', 'dynamic', 'helper', 'other', 'pairs', 'missing', 'alias')
    good = good and all(roots[name][1] for name in unknown) and len(roots) == len(want) + len(unknown)
    symbols = ('0010 g     F .text\t0008 _Z9root_calli\n0020 g     F .text\t0008 main\n'
               '0030 l     F .text\t0008 _Z9root_calli.cold\n')
    # The same name with another parameter type is another root
    good = good and program_roots(symbols) == {'_Z9root_calli'} != program_roots(symbols.replace('calli', 'calll'))
    print('self good' if good else f'self bad: {roots} {outside}')
    return 0 if good else 1


def main():
    if sys.argv[1:] == ['self']:
        return self_test()
    if len(sys.argv) != 3:
        sys.exit('usage: stack_use.py <program> <call graph>\n       stack_use.py self')
    code = subprocess.run(['objdump', '-t', '-d', '--no-show-raw-insn', sys.argv[1]], capture_output=True, text=True, check=True,
                          env={**os.environ, 'LC_ALL': 'C'}).stdout
    if 'file format elf64-x86-64' not in code:
        sys.exit('the program is not for x86-64')
    with open(sys.argv[2]) as file:
        roots, outside = stack_use(file.read(), tail_calls(code))
    if not roots:
        sys.exit('the call graph has no function root_<name>')
    if set(roots) != program_roots(code):
        sys.exit('the program and the call graph have different functions root_<name>, so they are not from one build')
    lines = [(root_name(symbol), size, why) for symbol, (size, why) in roots.items()]
    for name, size, why in sorted(lines, key=lambda line: (not line[2], -line[1], line[0])):
        print(f'unknown {name}: {why}' if why else f'{size} {name}')
    print('not included:', ' '.join(sorted(outside)) or 'none')
    return 1 if any(why for _, why in roots.values()) else 0


if __name__ == '__main__':
    sys.exit(main())
