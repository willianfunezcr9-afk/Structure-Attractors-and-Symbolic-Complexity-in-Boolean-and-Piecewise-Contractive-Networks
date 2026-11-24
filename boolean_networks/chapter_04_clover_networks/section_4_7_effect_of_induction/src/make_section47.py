#!/usr/bin/env python3
"""Section 4.7: tables, figures and summary numbers.

Inputs:
  data/generated/exact_networks.csv, exact_basins.csv    -- exact_observables.py (E1)
  data/generated/replication_runs.csv, paired_basins.csv -- paired_clover.py (E2)
  data/published/published_summary.csv, published_references.csv
      -- transcription of Tables 1-4 of Espana, Funez and Ugalde (2026),
         DOI 10.3934/dcdsb.2026051 (E3)
Outputs:
  results/tables/tab47_{recurrence,attractors,basins,transients}.tex
  results/figures/fig47_{exact_laws,periods,published_comparison,
                         basins_transients}.pdf
  results/numbers47.json   every numerical value quoted in Section 4.7,
                           including the chi-square tests of (E2) against (E1)

Exact laws are evaluated in rational arithmetic (fractions.Fraction); the
figures use Matplotlib mathtext with Computer Modern fonts, so no LaTeX
installation is required.

Requirements: Python >= 3.10, NumPy, SciPy, Matplotlib.
"""
from collections import defaultdict
from fractions import Fraction as Fr
import csv
import json
import logging
import math

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from scipy import stats

# fontTools warns about the fixed (epoch) font timestamps that make the PDFs
# byte-reproducible; the warning is harmless and silenced here.
logging.getLogger('fontTools').setLevel(logging.ERROR)

from paths import FIGURES as FIG, GENERATED, PUBLISHED, RESULTS, TABLES

for _d in (FIG, TABLES):
    _d.mkdir(parents=True, exist_ok=True)

N = 10                      # number of vertices
PS = (3, 6, 9)              # 10 p and 10 q
DEN = 10**(3 * N - 4)       # common denominator of the exact weights
U = (5, 50, 95)             # reported percentiles

# Validated categorical palette (light surface): blue, orange, aqua.
C_BLUE, C_ORANGE, C_AQUA = '#2a78d6', '#eb6834', '#1baf7a'
Q_COLORS = {3: C_BLUE, 6: C_ORANGE, 9: C_AQUA}
Q_MARKERS = {3: 'o', 6: 's', 9: '^'}
P_RAMP = {3: '#9ec5f4', 6: '#3987e5', 9: '#104281'}   # ordinal ramp for p
INK, MUTED, GRID = '#1f1f1e', '#5f5e5a', '#e2e1dc'

plt.rcParams.update({
    'text.usetex': False, 'mathtext.fontset': 'cm',
    'font.family': 'serif', 'font.serif': ['cmr10'], 'font.size': 10,
    'axes.formatter.use_mathtext': True, 'axes.unicode_minus': False,
    'axes.labelsize': 10, 'axes.titlesize': 10,
    'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
    'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
    'xtick.color': MUTED, 'ytick.color': MUTED,
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.linewidth': 0.7, 'xtick.major.width': 0.7, 'ytick.major.width': 0.7,
    'axes.axisbelow': True, 'pdf.fonttype': 42,
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
})


def rows(name):
    """Read a CSV file from data/published or data/generated as dicts."""
    folder = PUBLISHED if name.startswith('published_') else GENERATED
    with (folder / name).open(encoding='utf-8') as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------- data
nets = rows('exact_networks.csv')
basins = defaultdict(list)
for b in rows('exact_basins.csv'):
    basins[b['cuts'], b['eps']].append(b)
pub = {(round(10 * float(r['p'])), round(10 * float(r['q']))): r
       for r in rows('published_summary.csv')}
ref = {round(10 * float(r['p'])): r for r in rows('published_references.csv')}
runs = defaultdict(list)
for r in rows('replication_runs.csv'):
    runs[round(10 * float(r['p'])), round(10 * float(r['q']))].append(r)
sbas = defaultdict(list)
for r in rows('paired_basins.csv'):
    sbas[round(10 * float(r['p'])), round(10 * float(r['q']))].append(r)
assert all(len(runs[p, q]) == 500 for p in PS for q in PS)


def wkey(p, q):
    """Column of exact_networks.csv holding the integer weight of (p, q)."""
    return f'w_{p}{q}'


def law_net(p, q, f):
    """Exact law of a network-level observable: list of (value, weight)."""
    return [(f(r), int(r[wkey(p, q)])) for r in nets]


def law_basin(p, q, f):
    """Pooled (size-biased) basin law: P(omega, Lambda) proportional to P(omega).

    Equivalently, draw a realization with probability proportional to
    P(omega) N_A(omega) and then one of its attractors uniformly. This is the
    population law of the empirical distribution obtained by pooling all
    matched basins of independent realizations.
    """
    out = []
    for r in nets:
        w = int(r[wkey(p, q)])
        for b in basins[r['cuts'], r['eps']]:
            out.append((f(r, b), w))
    return out


def lower_quantile(law, u):
    """Q_u = min{x : F(x) >= u/100} for an exact discrete law."""
    acc, tot = 0, sum(w for _, w in law)
    agg = defaultdict(Fr)
    for v, w in law:
        agg[v] += w
    for v in sorted(agg):
        acc += agg[v]
        if 100 * acc >= u * tot:
            return v
    raise AssertionError


def expect(law):
    """Exact expectation of a discrete law, as a Fraction."""
    tot = sum(w for _, w in law)
    return sum(Fr(v) * w for v, w in law) / tot


def prob(law, pred):
    """Exact probability of the event {pred(value)}, as a Fraction."""
    tot = sum(w for _, w in law)
    return Fr(sum(w for v, w in law if pred(v))) / tot


def sample_q(values):
    """Hyndman--Fan type 7 (linear interpolation at rank 1+(m-1)u)."""
    return [float(np.quantile(np.asarray(values, float), u / 100, method='linear')) for u in U]


# --------------------------------------------------------- computations
num = {}
for p in PS:
    for q in PS:
        k = f'{p}{q}'
        S = runs[p, q]
        ell = law_net(p, q, lambda r: int(r['ell']))
        na = law_net(p, q, lambda r: int(r['n_cycles']))
        pm = law_net(p, q, lambda r: Fr(r['period_mean']))
        dtv = law_net(p, q, lambda r: Fr(r['dtv']))
        sm = law_net(p, q, lambda r: Fr(r['state_mean']))
        Rb = law_basin(p, q, lambda r, b: Fr(int(b['size_induced']), int(b['size_full'])))
        rho = law_basin(p, q, lambda r, b: Fr(int(b['size_induced']), int(b['size_full']))
                        * 2**(N - int(r['ell'])))
        dm = law_basin(p, q, lambda r, b: int(b['dmax_full']) - int(b['dmax_ind']))
        sdm = [int(b['max_depth_full']) - int(b['max_depth_induced']) for b in sbas[p, q]]
        # network-level conventions of the published experiment
        Rbar = law_net(p, q, lambda r: Fr(2)**(int(r['ell']) - N))      # ratio of mean basin sizes
        dmbar = law_net(p, q, lambda r: Fr(sum(int(b['dmax_full']) - int(b['dmax_ind'])
                                               for b in basins[r['cuts'], r['eps']]),
                                           int(r['n_cycles'])))
        el_s = {int(r['realization']): int(r['ell']) for r in S}
        sR = [int(b['size_induced']) / int(b['size_full']) for b in sbas[p, q]]
        srho = [x * 2**(N - el_s[int(b['realization'])]) for x, b in zip(sR, sbas[p, q])]
        Eell = expect(ell)
        num[k] = dict(
            E_ell=float(Eell),
            sd_ell=math.sqrt(float(expect([(v * v, w) for v, w in ell]) - Eell**2)),
            NA_q=[lower_quantile(na, u) for u in U], NA_E=float(expect(na)),
            P_dom=float(expect(law_net(p, q, lambda r: int(r['dominant'])))),
            P_onto=float(expect(law_net(p, q, lambda r: int(r['onto'])))),
            P_unif=float(expect(law_net(p, q, lambda r: int(r['max_uniform'])))),
            P_sharp=float(expect(law_net(p, q, lambda r: int(int(r['delta_sup']) == int(r['ell']) - 1)))),
            P_tail=float(prob(na, lambda v: v > 36)),
            P_pmax2l=float(prob(law_net(p, q, lambda r: int(r['period_max']) > 2 * int(r['ell'])), bool)),
            Pm_q=[float(lower_quantile(pm, u)) for u in U],
            dtv_q=[float(lower_quantile(dtv, u)) for u in U], dtv_P0=float(prob(dtv, lambda v: v == 0)),
            sm_q=[float(lower_quantile(sm, u)) for u in U],
            R_q=[float(lower_quantile(Rb, u)) for u in U],
            rho_q=[float(lower_quantile(rho, u)) for u in (5, 25, 50, 75, 95)],
            dm_q=[lower_quantile(dm, u) for u in U],
            Rbar_q=[float(lower_quantile(Rbar, u)) for u in U],
            Rbar_E=float(expect(Rbar)), Rbar_at_mean=2.0**(float(Eell) - N),
            dmbar_q=[float(lower_quantile(dmbar, u)) for u in U],
            s_Rbar=sample_q([2.0**(int(r['ell']) - N) for r in S]),
            s_dmbar=sample_q([float(r['mean_basin_max_reduction']) for r in S]),
            s_ell=[float(np.mean([int(r['ell']) for r in S])), float(np.std([int(r['ell']) for r in S], ddof=1))],
            s_NA=sample_q([int(r['n_cycles']) for r in S]),
            s_Pm=sample_q([float(r['period_mean']) for r in S]),
            s_R=sample_q(sR), s_rho=sample_q(srho), s_dm=sample_q(sdm),
            s_dtv=sample_q([float(r['total_variation']) for r in S]),
            s_unif=float(np.mean([int(r['max_reduction_uniform']) for r in S])),
        )
        # chi-square goodness of fit of sampled N_A against exact law
        pmf = defaultdict(Fr)
        for v, w in na:
            pmf[v] += Fr(w, DEN)
        obs = defaultdict(int)
        for r in S:
            obs[int(r['n_cycles'])] += 1
        bins, cur_e, cur_o = [], 0.0, 0
        for v in sorted(pmf):
            cur_e += 500 * float(pmf[v]); cur_o += obs.get(v, 0)
            if cur_e >= 5:
                bins.append((cur_o, cur_e)); cur_e, cur_o = 0.0, 0
        if cur_e > 0:
            o, e = bins.pop(); bins.append((o + cur_o, e + cur_e))
        o, e = np.array(bins).T
        if len(o) > 1:
            num[k]['chi2_p'] = float(stats.chisquare(o, e).pvalue)
            num[k]['chi2_df'] = len(o) - 1
        else:
            num[k]['chi2_p'] = 1.0
            num[k]['chi2_df'] = 0

# global facts
num['global'] = dict(
    cases=len(nets), basins=sum(len(v) for v in basins.values()),
    viol_size=sum(int(b['size_induced']) > int(b['size_full']) for v in basins.values() for b in v),
    viol_dmax=sum(int(b['dmax_full']) < int(b['dmax_ind']) for v in basins.values() for b in v),
    maxNA_folded=max(int(r['n_cycles']) for r in nets if r['cuts'] != '0' * (N - 2)),
    unfolded={r['eps']: int(r['n_cycles']) for r in nets if r['cuts'] == '0' * (N - 2)},
    sample_unif=[sum(int(r['max_reduction_uniform']) for p in PS for q in PS for r in runs[p, q]),
                 4500],
    min_chi2_p=min(num[f'{p}{q}']['chi2_p'] for p in PS for q in PS),
    binom_tail=float(stats.binom.cdf(25, 500, 0.7**8)),
)
for p in PS:
    gm = 0.5772156649
    est = sum(math.comb(N - 2, j) * (p / 10)**j * (1 - p / 10)**(N - 2 - j)
              * (1 + sum(1 / i for i in range(1, j + 2)) / -math.log(1 - p / 10))
              for j in range(N - 1))
    num['global'][f'prop_est_{p}'] = est
(RESULTS / 'numbers47.json').write_text(json.dumps(num, indent=1))


# --------------------------------------------------------------- tables
def fmt(x, d=2):
    if isinstance(x, (int, np.integer)) or (float(x).is_integer() and d == 0):
        return f'{int(x)}'
    return f'{x:.{d}f}'


def iv(qs, d=2):
    lo, med, hi = qs
    return f'${fmt(med, d)}\\;[{fmt(lo, d)},{fmt(hi, d)}]$'


def pub_iv(p, q, m, d=1):
    r = pub[p, q]
    return f'${r[m + "_median"]}\\;[{r[m + "_p05"]},{r[m + "_p95"]}]$'


def write_table(name, spec, head, body):
    lines = [r'\begin{tabular}{' + spec + '}', r'\hline'] + head + [r'\hline']
    for i, row in enumerate(body):
        end = r' \\[3pt]' if i in (2, 5) else r' \\'
        lines.append(' & '.join(row) + end)
    lines += [r'\hline', r'\end{tabular}']
    (TABLES / f'{name}.tex').write_text('\n'.join(lines) + '\n')


# Table 1: recurrence length
lines = [r'\begin{tabular}{cccccc}', r'\hline',
         r'$p$ & $\mathbb{E}_{p}[\ell]$ & $\mathrm{sd}_{p}(\ell)$ '
         r'& New sample & Published & Estimate~\eqref{eq:ExpecMax} \\', r'\hline']
for p in PS:
    a = num[f'{p}3']
    s = np.array([int(r['ell']) for q in PS for r in runs[p, q]])
    lines.append(f'${p/10:.1f}$ & ${a["E_ell"]:.3f}$ & ${a["sd_ell"]:.3f}$ & '
                 f'${s.mean():.3f}\\pm{s.std(ddof=1):.3f}$ & '
                 f'${ref[p]["ell_mean"]}\\pm{ref[p]["ell_sd"]}$ & '
                 f'${num["global"][f"prop_est_{p}"]:.2f}$ \\\\')
    num[f'{p}3'][f'pool_ell'] = [float(s.mean()), float(s.std(ddof=1))]
lines += [r'\hline', r'\end{tabular}']
(TABLES / 'tab47_recurrence.tex').write_text('\n'.join(lines) + '\n')

# Table 2: attractors and periods
body = []
for p in PS:
    for q in PS:
        a = num[f'{p}{q}']
        lo, med, hi = a['NA_q']
        body.append([f'${p/10:.1f}$', f'${q/10:.1f}$',
                     f'${med}\\;[{lo},{hi}]$', f'${a["NA_E"]:.2f}$', pub_iv(p, q, 'attractors'),
                     iv(a['Pm_q']), pub_iv(p, q, 'mean_period'), f'${a["P_dom"]:.3f}$'])
head = [r'& & \multicolumn{3}{c}{Number of attractors $N_{\mathcal{A}}$} & '
        r'\multicolumn{2}{c}{Mean period $\langle P\rangle$} & \\',
        r'\cline{3-5}\cline{6-7}',
        r'$p$ & $q$ & Exact $Q_{0.5}\,[Q_{0.05},Q_{0.95}]$ & $\mathbb{E}_{p,q}$ & Published '
        r'& Exact & Published & $\mathbb{P}_{p,q}(\mathsf{D})$ \\']
write_table('tab47_attractors', 'cc ccc cc c', head, body)

# Table 3: basins
body = []
for p in PS:
    for q in PS:
        a = num[f'{p}{q}']
        r5, r25, r50, r75, r95 = a['rho_q']
        body.append([f'${p/10:.1f}$', f'${q/10:.1f}$', iv(a['Rbar_q'], 4),
                     pub_iv(p, q, 'basin_ratio'),
                     f'${r50:.2f}\\;[{r5:.2f},{r95:.2f}]$',
                     iv(a['dtv_q'], 3), f'${a["dtv_P0"]:.3f}$'])
head = [r'$p$ & $q$ & $\bar{R}$ exact & $\bar{R}$ published & $\varrho$ exact '
        r'& $d_{\mathrm{TV}}$ exact & $\mathbb{P}_{p,q}(d_{\mathrm{TV}}=0)$ \\']
write_table('tab47_basins', 'cc cc c cc', head, body)

# Table 4: transients
body = []
for p in PS:
    for q in PS:
        a = num[f'{p}{q}']
        body.append([f'${p/10:.1f}$', f'${q/10:.1f}$', iv(a['dmbar_q']),
                     pub_iv(p, q, 'max_depth_reduction'), iv(a['sm_q']),
                     f'${a["P_sharp"]:.3f}$', f'${a["P_unif"]:.3f}$'])
head = [r'$p$ & $q$ & $\overline{\Delta\tau}_{\max}$ exact & $\overline{\Delta\tau}_{\max}$ published '
        r'& $\bar\delta$ exact & $\mathbb{P}_{p,q}(\delta^{*}=\ell-1)$ & $\mathbb{P}_{p,q}(\mathsf{U})$ \\']
write_table('tab47_transients', 'cc cc c cc', head, body)


# -------------------------------------------------------------- figures
def style(ax, ylab=None, xlab=None):
    ax.grid(axis='y', color=GRID, lw=0.6)
    if ylab: ax.set_ylabel(ylab)
    if xlab: ax.set_xlabel(xlab)


def panel(ax, tag):
    ax.text(-0.13, 1.04, f'({tag})', transform=ax.transAxes,
            ha='left', va='bottom', color=INK, fontsize=10, fontfamily='cmb10')


def cell_axis(ax):
    xs = [i + 0.25 * (i // 3) for i in range(9)]
    ax.set_xticks(xs)
    ax.set_xticklabels([f'{q/10:.1f}' for p in PS for q in PS])
    for j, p in enumerate(PS):
        ax.text(np.mean(xs[3 * j:3 * j + 3]), -0.22, rf'$p={p/10:.1f}$',
                transform=ax.get_xaxis_transform(), ha='center', va='top', color=INK)
    ax.set_xlim(xs[0] - 0.6, xs[-1] + 0.6)
    ax.tick_params(axis='x', length=0, pad=3)
    return xs


# Figure 1: exact law of ell and survival function of N_A
fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.75), gridspec_kw=dict(wspace=0.32))
ax = axes[0]
for j, p in enumerate(PS):
    pmf = defaultdict(Fr)
    for r in nets:
        pmf[int(r['ell'])] += Fr(int(r[wkey(p, 3)]), DEN)
    L = np.arange(2, N + 1)
    ax.bar(L + (j - 1) * 0.27, [float(pmf[l]) for l in L], width=0.25, color=P_RAMP[p],
           edgecolor='white', linewidth=0.6, label=rf'$p={p/10:.1f}$', zorder=2)
    m, s = num[f'{p}3']['E_ell'], float(ref[p]['ell_sd'])
ax.set_xticks(range(2, N + 1))
style(ax, r'$\mathbb{P}_{p}(\ell=L)$', r'Recurrence length $L$')
ax.set_ylim(0, None)
ax.legend(frameon=False, loc='upper right', handlelength=1.0)
panel(ax, 'a')
ax = axes[1]
for p in PS:
    pmf = defaultdict(Fr)
    for r in nets:
        pmf[int(r['n_cycles'])] += Fr(int(r[wkey(p, 6)]), DEN)
    xs = sorted(pmf)
    surv = [float(sum(pmf[v] for v in xs if v >= x)) for x in xs]
    ax.step(xs, surv, where='post', color=P_RAMP[p], lw=1.6, label=rf'$p={p/10:.1f}$', zorder=3)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlim(0.9, 140); ax.set_ylim(2e-4, 1.6)
ax.set_xticks([1, 2, 3, 5, 10, 20, 36, 52, 108])
ax.set_xticklabels(['1', '2', '3', '5', '10', '20', '36', '52', '108'])
ax.minorticks_off()
for lev, lab in ((0.5, r'$0.5$'), (0.05, r'$0.05$')):
    ax.axhline(lev, color=MUTED, lw=0.7, ls=(0, (3, 2)), zorder=1)
ax.axvspan(36.5, 51.5, color=GRID, alpha=0.7, lw=0, zorder=0)
ax.text(43, 0.32, r'gap', ha='center', va='center', color=MUTED, fontsize=8, rotation=90)
style(ax, r'$\mathbb{P}_{p,0.6}(N_{\mathcal{A}}\geq n)$', r'Number of attractors $n$')
ax.grid(False); ax.grid(axis='both', color=GRID, lw=0.5)
ax.legend(frameon=False, loc='lower left', handlelength=1.4)
panel(ax, 'b')
fig.savefig(FIG / 'fig47_exact_laws.pdf', metadata={'CreationDate': None})
plt.close(fig)

# Figure 2: periods versus recurrence length; dominant regime probability
fig, axes = plt.subplots(1, 2, figsize=(6.5, 2.85), gridspec_kw=dict(wspace=0.32, width_ratios=[1.15, 1]))
ax = axes[0]
joint = defaultdict(Fr)
for r in nets:
    joint[int(r['ell']), int(r['period_max'])] += sum(Fr(int(r[wkey(p, q)]), 9 * DEN) for p in PS for q in PS)
Ls = np.arange(1, N + 1)
ax.plot(Ls, 2.0**Ls, color=MUTED, lw=1.0, ls=(0, (1, 1.5)), zorder=1)
ax.plot(Ls, 2 * Ls, color=INK, lw=1.0, ls=(0, (4, 2)), zorder=1)
for (l, pmx), w in joint.items():
    ax.scatter(l, pmx, s=6 + 900 * float(w), color=C_BLUE, alpha=0.85,
               edgecolor='white', linewidth=0.6, zorder=3)
ax.set_yscale('log', base=2)
ax.set_xlim(1.4, 10.6); ax.set_ylim(0.8, 2**10.6)
ax.set_xticks(range(2, 11))
ax.set_yticks([1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024])
ax.set_yticklabels(['1', '2', '4', '8', '16', '32', '64', '128', '256', '512', '1024'])
ax.minorticks_off()
ax.text(8.15, 2**8.75, r'$P=2^{\ell}$', color=MUTED, fontsize=9, ha='right')
ax.text(10.5, 26, r'$P=2\ell$', color=INK, fontsize=9, ha='right')
style(ax, r'Maximal least period $P_{\max}$', r'Recurrence length $\ell$')
panel(ax, 'a')
ax = axes[1]
for q in PS:
    ax.plot([p / 10 for p in PS], [num[f'{p}{q}']['P_dom'] for p in PS], color=Q_COLORS[q],
            marker=Q_MARKERS[q], ms=6, lw=1.6, mec='white', mew=0.8, label=rf'$q={q/10:.1f}$', zorder=3)
ax.set_xticks([0.3, 0.6, 0.9]); ax.set_xlim(0.22, 0.98); ax.set_ylim(0, 1)
style(ax, r'$\mathbb{P}_{p,q}(\mathsf{D})$', r'Folding probability $p$')
ax.legend(frameon=False, loc='upper left', handlelength=1.6)
panel(ax, 'b')
fig.savefig(FIG / 'fig47_periods.pdf', metadata={'CreationDate': None})
plt.close(fig)


# Figure 3: published versus exact versus new sample
def pub3(p, q, m):
    r = pub[p, q]
    return [float(r[m + '_p05']), float(r[m + '_median']), float(r[m + '_p95'])]


SRC = [('Published (centre)', 'D', C_ORANGE, 'none'), ('Exact law (median)', 'o', C_BLUE, None),
       ('New sample (median)', 's', C_AQUA, None)]
specs = [('(a)', r'$N_{\mathcal{A}}$', 'attractors', 'NA_q', 's_NA', True),
         ('(b)', r'$\langle P\rangle$', 'mean_period', 'Pm_q', 's_Pm', False),
         ('(c)', r'$\bar{R}=2^{\ell-N}$', 'basin_ratio', 'Rbar_q', 's_Rbar', True),
         ('(d)', r'$\overline{\Delta\tau}_{\max}$', 'max_depth_reduction', 'dmbar_q', 's_dmbar', False)]
fig, axes = plt.subplots(2, 2, figsize=(6.5, 5.3), gridspec_kw=dict(hspace=0.62, wspace=0.30))
for ax, (tag, ylab, m, ek, sk, logy) in zip(axes.flat, specs):
    xs = cell_axis(ax)
    for j, (lab, mk, col, face) in enumerate(SRC):
        for i, (p, q) in enumerate((p, q) for p in PS for q in PS):
            a = num[f'{p}{q}']
            lo, med, hi = (pub3(p, q, m) if j == 0 else
                           [float(v) for v in (a[ek] if j == 1 else a[sk])])
            x = xs[i] + (j - 1) * 0.24
            ax.plot([x, x], [lo, hi], color=col, lw=1.2, solid_capstyle='round', zorder=2)
            ax.plot(x, med, marker=mk, ms=5.2 if mk != 'D' else 4.6, color=col,
                    mfc=face if face else col, mec=col if face else 'white', mew=1.1 if face else 0.7,
                    zorder=3, ls='none')
    if logy:
        ax.set_yscale('log')
    if m == 'attractors':
        ax.set_yticks([1, 3, 10, 30, 52]); ax.set_yticklabels(['1', '3', '10', '30', '52']); ax.minorticks_off()
    if m == 'basin_ratio':
        ax.set_yticks([0.003, 0.01, 0.03, 0.1, 0.3, 1])
        ax.set_yticklabels(['0.003', '0.01', '0.03', '0.1', '0.3', '1']); ax.minorticks_off()
    style(ax, ylab)
    ax.text(-0.15, 1.05, tag, transform=ax.transAxes, ha='left', va='bottom', color=INK, fontfamily='cmb10')
    ax.text(1.0, -0.22, r'$q$', transform=ax.transAxes, ha='left', va='top', color=MUTED, fontsize=9)
handles = [Line2D([0], [0], marker=mk, color=col, mfc=face if face else col, mec=col if face else 'white',
                  ms=5.5, lw=1.2, label=lab) for lab, mk, col, face in SRC]
fig.legend(handles=handles, ncol=3, loc='upper center', bbox_to_anchor=(0.5, 0.025), frameon=False)
fig.savefig(FIG / 'fig47_published_comparison.pdf', metadata={'CreationDate': None})
plt.close(fig)

# Figure 4: basin masses and sharpness of the transient bound
fig, axes = plt.subplots(2, 2, figsize=(6.5, 5.1), gridspec_kw=dict(hspace=0.62, wspace=0.32))
ax = axes[0, 0]
xs = cell_axis(ax)
for i, (p, q) in enumerate((p, q) for p in PS for q in PS):
    r5, r25, r50, r75, r95 = num[f'{p}{q}']['rho_q']
    c = Q_COLORS[q]
    ax.plot([xs[i]] * 2, [r5, r95], color=c, lw=1.0, zorder=2)
    ax.add_patch(plt.Rectangle((xs[i] - 0.22, r25), 0.44, r75 - r25, facecolor=c, alpha=0.28,
                               edgecolor=c, lw=0.8, zorder=2))
    ax.plot([xs[i] - 0.22, xs[i] + 0.22], [r50, r50], color=c, lw=2.0, zorder=3)
ax.axhline(1, color=INK, lw=0.7, ls=(0, (4, 2)), zorder=1)
ax.set_yscale('log', base=2)
ax.set_yticks([0.5, 0.71, 1, 1.41, 2, 2.83]); ax.set_yticklabels(['1/2', '', '1', '', '2', '']); ax.minorticks_off()
style(ax, r'$\varrho=b_{\mathcal{F}}/b_F$')
panel(ax, 'a')
ax = axes[0, 1]
xs = cell_axis(ax)
for i, (p, q) in enumerate((p, q) for p in PS for q in PS):
    a = num[f'{p}{q}']; lo, med, hi = a['dtv_q']; c = Q_COLORS[q]
    ax.plot([xs[i]] * 2, [lo, hi], color=c, lw=1.2, zorder=2)
    ax.plot(xs[i], med, marker=Q_MARKERS[q], ms=5.5, color=c, mec='white', mew=0.7, zorder=3)
    ax.text(xs[i], hi + 0.012, f'{a["dtv_P0"]:.2f}', ha='center', va='bottom', fontsize=7.5, color=MUTED)
ax.set_ylim(-0.01, 0.37)
style(ax, r'$d_{\mathrm{TV}}$')
panel(ax, 'b')
ax = axes[1, 0]
xs = cell_axis(ax)
for i, (p, q) in enumerate((p, q) for p in PS for q in PS):
    a = num[f'{p}{q}']
    ax.bar(xs[i], a['P_sharp'], width=0.62, color=Q_COLORS[q], edgecolor='white', lw=0.6, zorder=2)
    ax.text(xs[i], a['P_sharp'] + 0.012, f'{a["P_sharp"]:.2f}', ha='center', va='bottom', fontsize=7.5, color=INK)
ax.set_ylim(0, 1.12); ax.set_yticks([0, 0.25, 0.5, 0.75, 1])
style(ax, r'$\mathbb{P}_{p,q}(\delta^{*}=\ell-1)$')
panel(ax, 'c')
ax = axes[1, 1]
xs = cell_axis(ax)
for i, (p, q) in enumerate((p, q) for p in PS for q in PS):
    a = num[f'{p}{q}']; c = Q_COLORS[q]
    lo, med, hi = a['sm_q']
    ax.plot([xs[i]] * 2, [lo, hi], color=c, lw=1.2, zorder=2)
    ax.plot(xs[i], med, marker=Q_MARKERS[q], ms=5.5, color=c, mec='white', mew=0.7, zorder=3)
style(ax, r'$\bar\delta$')
ax.set_ylim(-0.2, 6.8)
panel(ax, 'd')
handles = [Line2D([0], [0], marker=Q_MARKERS[q], color=Q_COLORS[q], mec='white', ms=6, lw=1.4,
                  label=rf'$q={q/10:.1f}$') for q in PS]
fig.legend(handles=handles, ncol=3, loc='upper center', bbox_to_anchor=(0.5, 0.025), frameon=False,
           title='Inhibition probability', title_fontsize=9)
fig.savefig(FIG / 'fig47_basins_transients.pdf', metadata={'CreationDate': None})
plt.close(fig)
print('tables and figures written to', FIG)
