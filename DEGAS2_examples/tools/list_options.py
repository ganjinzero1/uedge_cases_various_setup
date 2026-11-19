#!/usr/bin/env python3
"""List every reaction and PMI that a DEGAS2 data/ directory offers.

    python3 tools/list_options.py <case_dir or data_dir> [--markdown] [--grep TEXT]

Reads data/reactions.input and data/pmi.input (4 logical lines per entry:
description, "name  reagents -> products", data file, type) and prints the
names you can put in the REACTION / PMI sections of input/pr.input.
"exists" tells whether the data (.nc) file is present in that data/ directory
(datasetup creates the .nc index files; the cross-section .nc files ship with DEGAS2).
"""
import argparse
import os
import re
import sys


def entries(path):
    lines = []
    with open(path) as f:
        for raw in f:
            s = raw.split('#', 1)[0].strip() if not raw.lstrip().startswith('#') else ''
            if s:
                lines.append(s)
    out = []
    for i, s in enumerate(lines):
        if re.search(r'\s(->|=>)\s', ' ' + s + ' ') and i >= 1 and i + 2 < len(lines):
            name, eq = s.split(None, 1)
            out.append(dict(name=name, eq=' '.join(eq.split()), desc=lines[i - 1],
                            file=lines[i + 1], type=lines[i + 2]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('dir')
    ap.add_argument('--markdown', action='store_true')
    ap.add_argument('--grep', default=None, help='only entries containing TEXT')
    a = ap.parse_args()
    d = a.dir if os.path.isfile(os.path.join(a.dir, 'reactions.input')) \
        else os.path.join(a.dir, 'data')
    base = os.path.dirname(os.path.abspath(d))      # paths in the files are ../data/... (relative to a case dir)
    for title, fname in (('REACTION', 'reactions.input'), ('PMI', 'pmi.input')):
        ents = entries(os.path.join(d, fname))
        if a.grep:
            g = a.grep.lower()
            ents = [e for e in ents if g in (e['name'] + e['eq'] + e['desc']).lower()]
        ex = lambda e: os.path.isfile(os.path.join(base, e['file'])) or \
            os.path.isfile(os.path.join(d, os.path.basename(e['file'])))
        if a.markdown:
            print(f'\n### {title} ({fname}, {len(ents)} entries)\n')
            print('| name | equation | type | description | data |')
            print('|---|---|---|---|---|')
            for e in ents:
                print(f"| `{e['name']}` | `{e['eq']}` | {e['type']} | {e['desc']} | "
                      f"{'yes' if ex(e) else '**missing**'} |")
        else:
            print(f'\n== {title}  ({fname}, {len(ents)} entries)')
            for e in ents:
                print(f"{e['name']:<22} {e['type']:<16} {'' if ex(e) else '[no data] '}"
                      f"{e['eq']}   # {e['desc']}")


if __name__ == '__main__':
    sys.exit(main())
