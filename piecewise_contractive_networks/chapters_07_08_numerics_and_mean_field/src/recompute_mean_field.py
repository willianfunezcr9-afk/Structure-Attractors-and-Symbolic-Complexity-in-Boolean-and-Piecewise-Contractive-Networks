"""Rerun the original mean-field computation and compare it with the archive.

The original program source/calcular_original.py (unaltered) is copied,
together with data/archived/datos_experimentales_80.csv, into a temporary
directory and executed there, so the archived files are never overwritten.
Its outputs are then compared with data/archived/:

  rho_por_t.csv          must be byte-identical;
  comparaciones_480.csv  every numeric entry must agree to a relative
                         tolerance of 1e-8 (the two least-squares columns
                         differ at the 1e-11 level across BLAS libraries);
  metricas.csv           same tolerance.

Requirements: NumPy, SciPy, Matplotlib. Running time: about 15 s.
"""
import csv
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from paths import DATA, SOURCE


def rows(path):
    with Path(path).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def compare(name, tmp, tol=1e-8):
    a, b = rows(DATA / name), rows(tmp / name)
    assert len(a) == len(b) and a[0].keys() == b[0].keys(), name
    worst = 0.0
    for r, s in zip(a, b):
        for k in r:
            if r[k] == s[k]:
                continue
            x, y = float(r[k]), float(s[k])
            d = abs(x - y) / max(abs(x), abs(y))
            worst = max(worst, d)
    assert worst <= tol, (name, worst)
    return worst


def main():
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        shutil.copy(SOURCE / 'calcular_original.py', tmp)
        shutil.copy(DATA / 'datos_experimentales_80.csv', tmp)
        subprocess.run([sys.executable, 'calcular_original.py'], cwd=tmp, check=True,
                       stdout=subprocess.DEVNULL)
        same = (DATA / 'rho_por_t.csv').read_bytes() == (tmp / 'rho_por_t.csv').read_bytes()
        assert same, 'rho_por_t.csv differs'
        w1 = compare('comparaciones_480.csv', tmp)
        w2 = compare('metricas.csv', tmp)
    print(f'OK: rho_por_t.csv byte-identical; comparaciones_480.csv max rel. diff {w1:.1e}; '
          f'metricas.csv max rel. diff {w2:.1e}')


if __name__ == '__main__':
    main()
