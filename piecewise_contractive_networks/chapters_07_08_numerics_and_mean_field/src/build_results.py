"""Check the archived observations and regenerate the displays of Chapters 7--8.

Inputs (data/archived/):
  datos_experimentales_80.csv            80 archived simulation summaries
  comparaciones_480.csv                  480 mean-field predictions
  rho_por_t.csv                          history input r_j(a; theta), j <= 320
  metricas.csv                           archived prediction errors
  modelo_cinetico_modulacion_q_resumen.csv  marginal summaries in q

Every archived prediction is recomputed from its input sequence before it is
plotted, and every archived error is recomputed before it is tabulated; the
script stops with an AssertionError on any disagreement.

Outputs:
  results/tables/{observed,power,errors}.tex
  results/figures/{observed_sizes,inhibition,powerlaw,binomial,poisson,
               exponential,joint,relaxation,history_field,cantor_gap}.pdf

The figures follow the conventions of the Part I figures (Computer Modern
mathtext, validated categorical palette, 6.5 in width); no LaTeX
installation is required.
"""
from pathlib import Path
from itertools import product
from fractions import Fraction
import csv
import logging
import math

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

logging.getLogger("fontTools").setLevel(logging.ERROR)

from paths import DATA, FIGURES as out, TABLES as tables

out.mkdir(parents=True, exist_ok=True)
tables.mkdir(parents=True, exist_ok=True)

U, A, N = (.3, .5), tuple(i / 10 for i in range(10)), (8, 9, 10, 11)
laws = {"Binomial": "Binomial", "Poisson truncada": "Truncated Poisson",
        "Exponencial truncada": "Discrete exponential"}
fields = {"a^t": r"$a^j$", "rho": r"$r_j(a;\theta)$"}

# ---------------------------------------------------------------- style
# Same conventions as the figures of Part I (Section 4.7).
C_BLUE, C_ORANGE, C_AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#1f1f1e", "#5f5e5a", "#e2e1dc"
LAW_COLOR = dict(zip(laws, (C_BLUE, C_ORANGE, C_AQUA)))
THETA_COLOR = {.3: C_BLUE, .5: C_ORANGE}
THETA_MARKER = {.3: "o", .5: "s"}
N_RAMP = dict(zip(N, ("#93bff2", "#4f93e3", "#2463b8", "#0e3a73")))  # ordinal
N_MARKER = dict(zip(N, ("o", "s", "^", "D")))
FIELD_LS = {"a^t": "-", "rho": (0, (4, 2))}

plt.rcParams.update({
    "text.usetex": False, "mathtext.fontset": "cm",
    "font.family": "serif", "font.serif": ["cmr10"], "font.size": 10,
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
    "axes.labelsize": 10, "axes.titlesize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 9,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
    "axes.axisbelow": True, "pdf.fonttype": 42,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})


def read(name):
    with (DATA / name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def key(r):
    return float(r["U"]), float(r["a"]), int(r["N"])


def close(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1e-8, abs_tol=1e-10), (a, b)


# ------------------------------------------------------- validation
obsrows = read("datos_experimentales_80.csv")
rows = read("comparaciones_480.csv")
obs = {key(r): r for r in obsrows}
pred = {(*key(r), r["campo"], r["modelo"]): r for r in rows}
hist = {(float(r["U"]), float(r["a"]), int(r["t"])): float(r["rho"])
        for r in read("rho_por_t.csv")}
assert len(obsrows) == 80 and set(obs) == set(product(U, A, N))
assert len(rows) == 480 and set(pred) == set(product(U, A, N, fields, laws))
assert len(hist) == 20 * 321 and min(hist.values()) >= 0 and max(hist.values()) <= .18 + 1e-14
assert all(int(r["n_pq"]) == 44 for r in obsrows)


def log_factors(s, n, law):
    """log G_N(s_j) for the three laws of Chapter 8."""
    if law == "Binomial":
        return n * np.log1p(s)
    k = np.arange(n + 1)
    w = s[:, None] ** k
    if law == "Poisson truncada":
        w = w / np.array([math.factorial(int(i)) for i in k])
    return np.log((w @ (2. ** k)) / w.sum(axis=1))


for (u, a, n, f, law), r in pred.items():
    for col in ("Cmax_exp", "DE_Cmax_exp", "alpha_exp", "DE_alpha_exp", "n_pq"):
        if col in r:                                   # archived file layout
            close(r[col], obs[u, a, n][col])
    close(r["c_exp"], float(obs[u, a, n]["Cmax_exp"]) / 2**n)
    s = a ** np.arange(513) if f == "a^t" else np.array([hist[u, a, j] for j in range(321)])
    logs = log_factors(s, n, law)
    close(logs.sum(), math.log(float(r["c_teor"])))
    if r["alpha_ventana_1_24"]:
        t = np.arange(1, 25)
        tails = np.array([logs[j:].sum() for j in t])
        assert np.all(tails > 0)
        close(math.exp(np.polyfit(t, np.log(-np.expm1(-tails)), 1)[0]), r["alpha_ventana_1_24"])

# Lemma lem:pcn-history-gap: r_j <= 0.18 * 2^{-j} for 0 < a <= 1/2.
for (u, a, j), v in hist.items():
    if 0 < a <= .5 and j >= 1:
        assert v <= .18 * 2.0**(-j) * (1 + 1e-12), (u, a, j, v)


# ----------------------------------------------------------- tables
def table(name, fmt, header, records):
    lines = [r"\begin{tabular}{" + fmt + "}", r"\hline",
             " & ".join(header) + r" \\", r"\hline"]
    lines.extend(" & ".join(map(str, row)) + r" \\" for row in records)
    (tables / (name + ".tex")).write_text("\n".join(lines + [r"\hline", r"\end{tabular}"]) + "\n")


def c(u, a, n):
    return float(obs[u, a, n]["Cmax_exp"]) / 2**n


def rho(u, a, n):
    return float(obs[u, a, n]["alpha_exp"])


def rmean(u, a):
    return np.mean([rho(u, a, n) for n in N])


table("observed", "rrrrr",
      ["$a$", r"$\overline c_{\rm obs}$ (0.3)", r"$\bar\rho$ (0.3)",
       r"$\overline c_{\rm obs}$ (0.5)", r"$\bar\rho$ (0.5)"],
      [[f"{a:.1f}", *[x for u in U for x in
        (f"{np.mean([c(u, a, n) for n in N]):.4f}", f"{rmean(u, a):.4f}" if a > u else "--")]]
       for a in A])
fits = []
for u, lo in [(0.3, .4), (0.3, .5), (0.3, .6), (0.5, .6)]:
    grid = np.array([a for a in A if a >= lo])
    x = np.log(grid - u)
    y = np.log([rmean(u, a) for a in grid])
    beta, b = np.polyfit(x, y, 1)
    fits.append((u, lo, len(grid), math.exp(b), beta,
                 1 - np.sum((y - beta * x - b)**2) / np.sum((y - y.mean())**2)))
table("power", "rlrrrr",
      [r"$\theta$", r"Fitted $a$ window", "Points", "$K$", r"$\beta$", r"$R^2_{\log}$"],
      [[u, "$" + str(lo) + r"\le a\le0.9$", l, f"{k:.4f}", f"{b:.4f}", f"{r:.4f}"]
       for u, lo, l, k, b, r in fits])


def sci(x):
    if x < 1e4:
        return f"{x:.2f}"
    m, e = f"{x:.2e}".split("e")
    return "$" + m + r"\times10^{" + str(int(e)) + "}$"


metrics = {(float(r["U"]), r["campo"], r["modelo"]): r for r in read("metricas.csv")}
errors = []
for u, f, law in product(U, fields, laws):
    v = np.array([float(pred[u, a, n, f, law]["c_teor"]) / c(u, a, n) for a, n in product(A, N)])
    ix = [i for i, (a, n) in enumerate(product(A, N)) if a > u]
    mape = 100 * np.mean(np.abs(v[ix] - 1))
    rmse = np.sqrt(np.mean(np.log10(v)**2))
    close(mape, metrics[u, f, law]["MAPE_activo"])
    close(rmse, metrics[u, f, law]["RMSE_log10"])
    errors.append((u, fields[f], laws[law], sci(mape), f"{rmse:.3f}"))
table("errors", "rllrr", [r"$\theta$", "Input", "Law", r"MAPE (\%)", "Log RMSE"], errors)


# ---------------------------------------------------------- figures
def style(ax, ylab=None, xlab=None):
    ax.grid(axis="y", color=GRID, lw=0.5)
    if ylab:
        ax.set_ylabel(ylab)
    if xlab:
        ax.set_xlabel(xlab)


def panel(ax, tag, title=None):
    ax.text(-0.13, 1.04, f"({tag})", transform=ax.transAxes, ha="left", va="bottom",
            color=INK, fontsize=10, fontfamily="cmb10")
    if title:
        ax.text(0.0, 1.04, title, transform=ax.transAxes, ha="left", va="bottom", color=INK)


def a_axis(ax):
    ax.set_xticks(A[::2] + (0.9,))
    ax.set_xticklabels([f"{a:.1f}" for a in A[::2] + (0.9,)])
    ax.set_xlim(-0.04, 0.94)


def save(fig, name):
    fig.savefig(out / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def pair(height=2.8, wspace=0.30):
    return plt.subplots(1, 2, figsize=(6.5, height), gridspec_kw=dict(wspace=wspace))


def legend_below(fig, handles, ncol, y=-0.02):
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol,
               frameon=False, handlelength=2.2, columnspacing=1.6)


# Figure: observed terminal count by size (Chapter 7)
fig, axes = pair()
for tag, ax, u in zip("ab", axes, U):
    ax.axhline(1, color=MUTED, lw=0.7, ls=(0, (1, 1.5)), zorder=1)
    ax.axvline(u, color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
    ax.text(u + 0.015, 21.2, r"$a=a_0$", color=MUTED, fontsize=8, va="top")
    for n in N:
        ax.plot(A, [c(u, a, n) for a in A], color=N_RAMP[n], marker=N_MARKER[n], ms=4,
                mec="white", mew=0.5, lw=1.3, zorder=3)
    a_axis(ax)
    ax.set_ylim(0, 22)
    style(ax, r"$c_{\rm obs}=C^{\rm obs}_{\max}/2^N$" if tag == "a" else None,
          r"Contraction parameter $a$")
    panel(ax, tag, rf"   $\theta={u}$")
legend_below(fig, [Line2D([], [], color=N_RAMP[n], marker=N_MARKER[n], mec="white", lw=1.3,
                          label=rf"$N={n}$") for n in N], 4)
save(fig, "observed_sizes")

# Figure: marginal dependence on the inhibition probability (Chapter 7)
qdata = read("modelo_cinetico_modulacion_q_resumen.csv")
fig, axes = pair()
for tag, ax, col, lab in zip("ab", axes, ["c_inf_norm", "rho"],
                             [r"Normalized terminal count", r"Mean relaxation factor $\bar\rho$"]):
    for u in U:
        d = sorted((r for r in qdata if float(r["theta"]) == u), key=lambda r: float(r["q"]))
        ax.plot([float(r["q"]) for r in d], [float(r[col]) for r in d], color=THETA_COLOR[u],
                marker=THETA_MARKER[u], ms=4, mec="white", mew=0.5, lw=1.4, zorder=3)
    ax.set_xticks([0, .2, .4, .6, .8, 1])
    style(ax, lab, r"Inhibition probability $q$")
    panel(ax, tag)
axes[0].set_ylim(0, 21)
axes[1].set_ylim(0.3, 0.7)
legend_below(fig, [Line2D([], [], color=THETA_COLOR[u], marker=THETA_MARKER[u], mec="white",
                          lw=1.4, label=rf"$\theta={u}$") for u in U], 2)
save(fig, "inhibition")

# Figure: power-law diagnostics on logarithmic axes (Chapter 7)
fig, axes = pair()
win_ls = {.4: "-", .5: (0, (4, 2)), .6: (0, (1, 1.5))}
handles = [Line2D([], [], color=INK, marker="o", ls="none", ms=4, label=r"$\bar\rho(a)$")]
for tag, ax, u in zip("ab", axes, U):
    aa = np.array([a for a in A if a > u])
    ax.scatter(aa - u, [rmean(u, a) for a in aa], s=20, color=INK, zorder=4)
    for u1, lo, l, k, b, _ in fits:
        if u1 != u:
            continue
        xx = np.linspace(lo - u, 0.9 - u, 100)
        ax.plot(xx, k * xx**b, color=THETA_COLOR[u], ls=win_ls[lo], lw=1.3, zorder=3)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ticks = [round(a - u, 1) for a in aa]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:.1f}" for t in ticks])
    ax.set_yticks([0.3, 0.4, 0.5, 0.6, 0.8])
    ax.set_yticklabels(["0.3", "0.4", "0.5", "0.6", "0.8"])
    ax.minorticks_off()
    ax.set_ylim(0.27, 0.9)
    style(ax, r"$\bar\rho$ (log scale)" if tag == "a" else None, r"$a-a_0$ (log scale)")
    panel(ax, tag, rf"   $\theta={u}$")
for lo in (.4, .5, .6):
    handles.append(Line2D([], [], color=MUTED, ls=win_ls[lo], lw=1.3,
                          label=rf"fit on ${lo}\leq a\leq 0.9$"))
legend_below(fig, handles, 4)
save(fig, "powerlaw")

# Mean-field figures (Chapter 8), N = 10
size = 10


def observed(ax, u, factor=False):
    active = [a for a in A if (not factor or a > u)]
    yy = [rho(u, a, size) if factor else c(u, a, size) for a in active]
    ee = [float(obs[u, a, size]["DE_alpha_exp" if factor else "DE_Cmax_exp"]) /
          (1 if factor else 2**size) for a in active]
    ax.errorbar(active, yy, yerr=ee, fmt="o", color=INK, ms=3.5, mec="white", mew=0.5,
                capsize=2, elinewidth=0.8, lw=0.8, zorder=5)


def curve(ax, u, f, law, factor=False):
    k = "alpha_ventana_1_24" if factor else "c_teor"
    ax.plot(A, [float(pred[u, a, size, f, law][k] or "nan") for a in A], color=LAW_COLOR[law],
            ls=FIELD_LS[f], lw=1.4, zorder=3)


obs_handle = Line2D([], [], color=INK, marker="o", ms=4, mec="white", ls="none",
                    label=r"observed $c_{\rm obs}$ ($\pm$1 s.d.)")
for law, name in zip(laws, ["binomial", "poisson", "exponential"]):
    fig, axes = pair()
    for tag, ax, u in zip("ab", axes, U):
        observed(ax, u)
        for f in fields:
            curve(ax, u, f, law)
        ax.set_yscale("log")
        a_axis(ax)
        style(ax, r"$E_\infty$ and $c_{\rm obs}$ (log scale)" if tag == "a" else None,
              r"Contraction parameter $a$")
        panel(ax, tag, rf"   $\theta={u}$")
    legend_below(fig, [obs_handle] + [Line2D([], [], color=LAW_COLOR[law], ls=FIELD_LS[f], lw=1.4,
                                             label=laws[law] + ", input " + fields[f])
                                      for f in fields], 3)
    save(fig, name)

fig, axes = plt.subplots(2, 2, figsize=(6.5, 5.2), gridspec_kw=dict(hspace=0.42, wspace=0.30))
tags = iter("abcd")
for row, f in zip(axes, fields):
    for ax, u in zip(row, U):
        observed(ax, u)
        for law in laws:
            curve(ax, u, f, law)
        ax.set_yscale("log")
        a_axis(ax)
        style(ax, r"Normalized count (log scale)" if u == .3 else None,
              r"Contraction parameter $a$" if f == "rho" else None)
        panel(ax, next(tags), rf"   $\theta={u}$, input {fields[f]}")
legend_below(fig, [obs_handle] + [Line2D([], [], color=LAW_COLOR[l], lw=1.4, label=laws[l])
                                  for l in laws], 4, y=0.0)
save(fig, "joint")

fig, axes = pair()
for tag, ax, u in zip("ab", axes, U):
    ax.plot(A[1:], A[1:], color=MUTED, lw=0.9, ls=(0, (1, 1.5)), zorder=2)
    observed(ax, u, True)
    for law in laws:
        curve(ax, u, "rho", law, factor=True)
    a_axis(ax)
    ax.set_ylim(0, 1)
    style(ax, r"Relaxation factor" if tag == "a" else None, r"Contraction parameter $a$")
    panel(ax, tag, rf"   $\theta={u}$")
legend_below(fig, [Line2D([], [], color=INK, marker="o", ms=4, mec="white", ls="none",
                          label=r"observed $\rho$ ($\pm$1 s.d.)")] +
             [Line2D([], [], color=LAW_COLOR[l], ls=FIELD_LS["rho"], lw=1.4,
                     label=laws[l] + r", $r_j$") for l in laws] +
             [Line2D([], [], color=MUTED, ls=(0, (1, 1.5)), lw=0.9, label=r"$a$ (input $a^j$)")], 3)
save(fig, "relaxation")

# Figure: the history input r_j(a; theta) and the bound of Lemma lem:pcn-history-gap
fig, axes = pair()
A_SHOW = (.5, .7, .8, .9)
A_COLOR = dict(zip(A_SHOW, ("#93bff2", "#4f93e3", "#2463b8", "#0e3a73")))
A_MARK = dict(zip(A_SHOW, ("o", "s", "^", "D")))
jj = np.arange(1, 41)
for tag, ax, u in zip("ab", axes, U):
    ax.plot(jj, .18 * 2.0**(-jj), color="#c9c7bf", lw=3.2, solid_capstyle="round", zorder=1)
    for a in A_SHOW:
        y = np.array([hist[u, a, j] for j in jj])
        m = y > 0
        ax.plot(jj[m], y[m], color=A_COLOR[a], marker=A_MARK[a], ms=3, mec="white", mew=0.4,
                lw=1.1, zorder=3)
    ax.set_yscale("log")
    ax.set_xlim(0, 41)
    ax.set_ylim(1e-8, 0.3)
    style(ax, r"$r_j(a;\theta)$ (log scale)" if tag == "a" else None, r"Model time $j$")
    panel(ax, tag, rf"   $\theta={u}$")
legend_below(fig, [Line2D([], [], color=A_COLOR[a], marker=A_MARK[a], mec="white", lw=1.1,
                          label=rf"$a={a}$") for a in A_SHOW] +
             [Line2D([], [], color="#c9c7bf", lw=3.2, label=r"$0.18\cdot2^{-j}$")], 5)
save(fig, "history_field")

# Figure: covers of the endpoint set K_a and a separated threshold (Chapter 6)
a_c, theta_c = Fraction(1, 3), Fraction(1, 6)
fig, ax = plt.subplots(figsize=(6.5, 2.1))
for t in range(1, 5):
    lefts = sorted({(1 - a_c) * sum(a_c**j * e for j, e in enumerate(eps))
                    for eps in product((0, 1), repeat=t)})
    hit = [l <= theta_c <= l + a_c**t for l in lefts]
    for l, h in zip(lefts, hit):
        ax.add_patch(plt.Rectangle((float(l), t - 0.32), float(a_c**t), 0.64,
                                   color=C_ORANGE if h else C_BLUE, lw=0, zorder=3))
    ax.text(1.02, t, rf"$t={t}$", va="center", color=INK, fontsize=9)
ax.axvline(float(theta_c), color=INK, lw=0.9, ls=(0, (3, 2)), zorder=4)
ax.text(float(theta_c) + 0.008, 0.08, r"$\theta=1/6$", ha="left", va="top", color=INK, fontsize=9)
ax.set_xlim(0, 1)
ax.set_ylim(4.55, -0.05)
ax.set_yticks([])
ax.spines["left"].set_visible(False)
ax.set_xticks([0, 1/9, 2/9, 1/3, 2/3, 1])
ax.set_xticklabels(["0", "1/9", "2/9", "1/3", "2/3", "1"])
ax.set_xlabel(r"Coordinate value")
legend_below(fig, [plt.Rectangle((0, 0), 1, 1, color=C_ORANGE, lw=0, label=r"cover meeting $\theta$"),
                   plt.Rectangle((0, 0), 1, 1, color=C_BLUE, lw=0, label=r"cover separated from $\theta$")],
             2, y=-0.08)
save(fig, "cantor_gap")

print("Validated 80 observations, 480 predictions, finite-window fits and archived errors; "
      "generated ten figures and three tables.")
