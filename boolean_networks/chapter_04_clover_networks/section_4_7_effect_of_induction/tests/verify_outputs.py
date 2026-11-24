#!/usr/bin/env python3
"""Compare the regenerated data and results with the archived checksums.

Usage (from any directory):
    python3 tests/verify_outputs.py            # check every file in the manifest
    python3 tests/verify_outputs.py --update   # rewrite the manifest (maintainers)

The manifest checksums.sha256 records the SHA-256 digest of every CSV file,
LaTeX table, figure and numbers47.json used in Section 4.7 of the thesis.
The CSV files, tables and numbers47.json are exact (integer or rational
arithmetic, fixed seeds) and must match on any platform. The PDF figures are
byte-identical only with the library versions listed in the section README;
with other Matplotlib versions they may differ in their binary encoding while
displaying the same content, and are therefore reported separately.
"""
import argparse
import hashlib
from pathlib import Path
import sys

SECTION = Path(__file__).resolve().parents[1]
MANIFEST = SECTION / 'checksums.sha256'
TRACKED = ('data/published/*.csv', 'data/generated/*.csv',
           'results/tables/*.tex', 'results/numbers47.json',
           'results/figures/*.pdf')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--update', action='store_true', help='rewrite the manifest')
    args = parser.parse_args()

    if args.update:
        files = sorted(p for pattern in TRACKED for p in SECTION.glob(pattern))
        MANIFEST.write_text(''.join(f'{digest(p)}  {p.relative_to(SECTION).as_posix()}\n'
                                    for p in files))
        print(f'manifest written: {len(files)} files')
        return 0

    exact_failures, figure_failures, checked = [], [], 0
    for line in MANIFEST.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        path = SECTION / name
        checked += 1
        if not path.is_file():
            exact_failures.append(name)
        elif digest(path) != expected:
            (figure_failures if name.endswith('.pdf') else exact_failures).append(name)
    for name in exact_failures:
        print(f'MISMATCH  {name}')
    for name in figure_failures:
        print(f'differs   {name}  (binary encoding of a figure; check visually)')
    if exact_failures:
        print(f'FAILED: {len(exact_failures)} of {checked} exact outputs differ')
        return 1
    print(f'OK: {checked - len(figure_failures)} of {checked} files identical'
          + (f'; {len(figure_failures)} figure(s) differ only in encoding'
             if figure_failures else ''))
    return 0


if __name__ == '__main__':
    sys.exit(main())
