import pathlib
import sys, pandas as pd, numpy as np, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt
mpl.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 8, "axes.labelsize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.8, "pdf.fonttype": 42})
S = str(pathlib.Path(__file__).resolve().parent.parent) + '/'; OUT = sys.argv[1]
SP = ["L. rhamnosus", "L. delbrueckii", "L. plantarum"]
LAB = {"L. rhamnosus": "Lcb. rhamnosus", "L. delbrueckii": "Lab. delbrueckii", "L. plantarum": "Lpb. plantarum"}
PAL = {"L. rhamnosus": "#BC3C29", "L. delbrueckii": "#0072B5", "L. plantarum": "#E18727"}
def it(n): return "$\\it{" + n.replace(" ", r"\ ") + "}$"
pw = pd.read_csv(S + 'an/dnds_sensitivity.csv'); pw = pw[pw.analysis == 'primary'].pivot(index='gene', columns='species', values='omega')
m = pd.read_csv(S + 'an/m0_m2_fits.csv')
m0 = m.pivot(index='gene', columns='species', values='omega_M0'); mi = m.pivot(index='gene', columns='species', values='omega_internal')
mt = m.pivot(index='gene', columns='species', values='omega_terminal')
FLOOR = 1e-3
import json
fig = plt.figure(figsize=(7.1, 5.9))
gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.15], wspace=0.42, hspace=0.62)
axes = [fig.add_subplot(gs[0, i]) for i in range(4)]
titles = ['Pairwise NG86', 'Codon model M0', 'Two-ratio model,\ninternal branches']
for ax, d, t, L in zip(axes[:3], [pw, m0, mi], titles, 'ABC'):
    x = np.arange(3)
    for g in d.index:
        ax.plot(x, [max(d.loc[g, s], FLOOR) for s in SP], color='#BBBBBB', lw=0.6, zorder=1)
    for i, s in enumerate(SP):
        v = np.maximum(d[s].values, FLOOR)
        ax.scatter(np.full(len(v), i), v, s=14, color=PAL[s], zorder=3, lw=0)
        ax.plot([i - 0.25, i + 0.25], [np.median(d[s])] * 2, color='#1B1B1B', lw=1.4, zorder=4)
    ax.set_yscale('log'); ax.set_ylim(8e-4, 1.2); ax.set_xticks(x)
    ax.set_xticklabels([it(LAB[s]) for s in SP], fontsize=6.5, rotation=35, ha='right', rotation_mode='anchor')
    ax.set_title(t, fontsize=7.5); ax.text(-0.28, 1.08, L, transform=ax.transAxes, fontweight='bold', fontsize=11, va='top')
    for sp_ in ['top', 'right']: ax.spines[sp_].set_visible(False)
axes[0].set_ylabel('dN/dS (ω)')
ax = axes[3]
for s in SP:
    ax.scatter(np.clip(mi[s], FLOOR, 12), np.clip(mt[s], FLOOR, 12), s=16, color=PAL[s], lw=0, label=it(LAB[s]))
ax.plot([FLOOR, 12], [FLOOR, 12], ls=(0, (3, 2)), color='#777777', lw=0.7)
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(8e-4, 12); ax.set_ylim(8e-4, 12)
ax.set_xlabel('ω, internal branches'); ax.set_ylabel('ω, terminal branches')
ax.legend(frameon=False, fontsize=6.3, loc='upper left', handletextpad=0.2, borderaxespad=0.1)
ax.text(-0.36, 1.08, 'D', transform=ax.transAxes, fontweight='bold', fontsize=11, va='top')
for sp_ in ['top', 'right']: ax.spines[sp_].set_visible(False)
# ---- row 2: background core genes
core = {g['id']: g['repair_gene'] for g in json.load(open(S + 'an/bg/core_genes.json'))}
bg = pd.read_csv(S + 'an/bg/bg_dnds.csv'); bg = bg[bg.core_id.map(lambda x: not core[x])].copy()
bg.loc[bg.n_valid_pairs < 30, 'omega'] = np.nan
B = bg.pivot(index='core_id', columns='species', values='omega')
gsb = gs[1, :].subgridspec(1, 2, width_ratios=[1, 1.25], wspace=0.3)
ax = fig.add_subplot(gsb[0])
rng = np.random.default_rng(3)
for i, s_ in enumerate(SP):
    v = np.maximum(B[s_].dropna().values, FLOOR)
    vp = ax.violinplot(np.log10(v), positions=[i], widths=0.8, showextrema=False)
    for b in vp['bodies']: b.set_facecolor(PAL[s_]); b.set_alpha(0.22); b.set_edgecolor('none')
    ax.plot([i - 0.32, i + 0.32], [np.log10(np.median(B[s_].dropna()))] * 2, color=PAL[s_], lw=1.6, zorder=3)
    r = np.maximum(pw[s_].values, FLOOR)
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(r)), np.log10(r), s=13, facecolor='white', edgecolor='#1B1B1B', lw=0.7, zorder=4)
ax.set_xticks(range(3)); ax.set_xticklabels([it(LAB[s_]) for s_ in SP], fontsize=6.5, rotation=20, ha='right', rotation_mode='anchor')
ax.set_yticks([-3, -2, -1, 0]); ax.set_yticklabels(['0.001', '0.01', '0.1', '1']); ax.set_ylim(-3.15, 0.35)
ax.set_ylabel('dN/dS (ω)'); ax.set_title('Background core genes (violins)\nand DNA-repair genes (circles)', fontsize=7.5)
ax.text(-0.2, 1.1, 'E', transform=ax.transAxes, fontweight='bold', fontsize=11, va='top')
for sp_ in ['top', 'right']: ax.spines[sp_].set_visible(False)
ax = fig.add_subplot(gsb[1])
pairs = [('L. delbrueckii', 'L. plantarum'), ('L. delbrueckii', 'L. rhamnosus'), ('L. plantarum', 'L. rhamnosus')]
for i, (a, c) in enumerate(pairs):
    bb = B[[a, c]].dropna(); bb = bb[(bb[a] > 0) & (bb[c] > 0)]
    lb = np.log10(bb[a] / bb[c])
    vp = ax.violinplot(lb, positions=[i], widths=0.8, showextrema=False)
    for b in vp['bodies']: b.set_facecolor('#8A8A8A'); b.set_alpha(0.25); b.set_edgecolor('none')
    ax.plot([i - 0.32, i + 0.32], [np.median(lb)] * 2, color='#555555', lw=1.6, zorder=3)
    rr = pw[[a, c]]; rr = rr[(rr[a] > 0) & (rr[c] > 0)]
    ax.scatter(i + rng.uniform(-0.12, 0.12, len(rr)), np.log10(rr[a] / rr[c]), s=13, facecolor='white', edgecolor='#1B1B1B', lw=0.7, zorder=4)
ax.axhline(0, ls=(0, (3, 2)), color='#777777', lw=0.7)
short = {'L. delbrueckii': 'del', 'L. plantarum': 'pla', 'L. rhamnosus': 'rha'}
ax.set_xticks(range(3)); ax.set_xticklabels([it(LAB[a]) + ' /\n' + it(LAB[c]) for a, c in pairs], fontsize=6.5)
ax.set_yticks([-2, -1, 0, 1, 2]); ax.set_yticklabels(['0.01', '0.1', '1', '10', '100'])
ax.set_ylabel('Ratio of ω between species'); ax.set_title('Species ratio of ω per gene', fontsize=7.5)
ax.text(-0.17, 1.1, 'F', transform=ax.transAxes, fontweight='bold', fontsize=11, va='top')
for sp_ in ['top', 'right']: ax.spines[sp_].set_visible(False)
for ext in ('png', 'pdf'):
    fig.savefig(f'{OUT}/Figure_dnds_models.{ext}', dpi=600 if ext == 'png' else None, bbox_inches='tight', facecolor='white')
