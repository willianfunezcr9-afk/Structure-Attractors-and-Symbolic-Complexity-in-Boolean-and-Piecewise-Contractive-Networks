"""Table tab:pcn-mf-clock: rebase the memory input at model time j=1.

Reads data/archived/comparaciones_480.csv and writes
results/tables/clock_diagnostic.tex. No parameter is fitted.
"""
from collections import defaultdict
from pathlib import Path
import csv
import math

from paths import DATA, TABLES
names = {
    "Binomial": "Binomial",
    "Poisson truncada": "Truncated Poisson",
    "Exponencial truncada": "Discrete exponential",
}


def first_factor(law, n):
    if law == "Binomial":
        return float(2**n)
    weights = [1 / math.factorial(k) if law == "Poisson truncada" else 1
               for k in range(n + 1)]
    return math.fsum((2**k) * w for k, w in enumerate(weights)) / math.fsum(weights)


groups = defaultdict(dict)
with (DATA / "comparaciones_480.csv").open(encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        theta, a, n = row["U"], row["a"], int(row["N"])
        law, field = row["modelo"], row["campo"]
        key = (float(a), n, field)
        group = groups[float(theta), law]
        assert key not in group
        group[key] = float(row["c_teor"]), float(row["c_exp"])

lines = [
    r"\begin{tabular}{llrrr}",
    r"\hline",
    r"$\theta$ & Law & $a^j$ from $j=0$ & $a^j$ from $j=1$ & $r_j$ \\",
    r"\hline",
]
for theta in (.3, .5):
    for law, name in names.items():
        d = groups[theta, law]
        logs = ([], [], [])
        assert len(d) == 80
        for a in (k / 10 for k in range(10)):
            for n in range(8, 12):
                geom, obs = d[a, n, "a^t"]
                history, obs_again = d[a, n, "rho"]
                assert obs == obs_again > 0
                rebased = geom / first_factor(law, n)
                if a == 0:
                    assert math.isclose(rebased, 1.0) and math.isclose(history, 1.0)
                for ls, pred in zip(logs, (geom, rebased, history)):
                    ls.append(math.log10(pred / obs))
        rmse = [math.sqrt(math.fsum(x*x for x in ls) / len(ls)) for ls in logs]
        lines.append(f"{theta} & {name} & " + " & ".join(f"{v:.3f}" for v in rmse) + r" \\")
lines += [r"\hline", r"\end{tabular}"]
TABLES.mkdir(parents=True, exist_ok=True)
(TABLES / "clock_diagnostic.tex").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
