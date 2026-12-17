"""Apply the glutathione correction and the Nox label change to the panel tables written by the notebook.

The notebook scored glutathione synthesis from the Prokka symbols gshF, gshA and gshB. In Lpb. plantarum the
bifunctional enzyme is annotated gshAB and was missed. A genome is now scored as carrying GshAB when the reviewed
GshAB query (UniProt Q8DXM9, 'gshF' in an/panel_uniprot_hits.csv) is matched at >= 25% identity over >= 65% of its
length, the relaxed threshold of the reviewed-reference screen. Calls that change are marked
'sequence_supported_reviewed_reference'. Nox rows get a label that no longer implies the water-forming enzyme.
All summary tables are recomputed from the corrected per-genome calls.

usage: python gsh_correction.py <notebook result folder> <output folder>"""
import sys, pathlib, numpy as np, pandas as pd
S = pathlib.Path(__file__).resolve().parent.parent
IN, OUT = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
FOCAL = {'L. rhamnosus': 'Vahe', 'L. delbrueckii': 'IAHAHI', 'L. plantarum': 'ZPZ'}
GSH = 'Glutathione_system'
OLD_NOX = 'Water-forming NADH oxidase; generic ndh excluded'
NEW_NOX = 'NADH oxidase (water- and peroxide-forming types not distinguished); generic ndh excluded'
OLD_GSH = 'Glutathione biosynthesis markers: gshF OR (gshA AND gshB)'
NEW_GSH = 'Glutathione biosynthesis markers: gshF or gshAB OR (gshA AND gshB)'

hits = S / 'an/panel_uniprot_hits.csv'                      # written by panel_uniprot.py
h = pd.read_csv(hits if hits.exists() else S / 'results/S31B.csv')   # the same hits as published in Table S31B
gshab = set(h[(h['query'] == 'gshF') & (h.identity >= 0.25) & (h.query_coverage >= 0.65)].accession)

def fix_calls(c):
    c = c.copy()
    c['rule'] = c.rule.replace({OLD_NOX: NEW_NOX, OLD_GSH: NEW_GSH})
    acc = np.where(c.is_focal, c.species.map(FOCAL), c.accession)
    m = (c.target == GSH) & pd.Series(acc, index=c.index).isin(gshab) & (c.call != 1)
    c.loc[m, 'call'] = 1.0
    c.loc[m, 'component_calls'] = c.loc[m, 'component_calls'].str.replace('gshF=0', 'gshF/gshAB=1', regex=False)
    c.loc[m, 'evidence'] = 'sequence_supported_reviewed_reference'
    return c

def summarise(c, panel):
    rows = []
    for (sp, tg), g in c.groupby(['species', 'target'], sort=False):
        ref, foc = g[~g.is_focal], g[g.is_focal]
        ev = ref.call.notna().sum(); pres = int((ref.call == 1).sum())
        rows.append(dict(panel=panel, target=tg, species=sp, strain=FOCAL[sp], focal_present=foc.call.iloc[0],
                         reference_present=pres, reference_evaluated=ev, reference_total=len(ref), reference_unresolved=len(ref) - ev,
                         reference_prevalence_pct=100 * pres / ev if ev else np.nan,
                         annotation_only_genomes=int((ref.evidence == 'contains_annotation_only').sum()),
                         unresolved_genomes=int(ref.call.isna().sum())))
    return pd.DataFrame(rows)

def patch(old, new, keys, cols):
    """Replace the glutathione rows of a notebook summary table with recomputed values; other rows are kept as written."""
    old = old.copy(); idx = old.set_index(keys).index; nw = new.set_index(keys)
    for i, k in enumerate(idx):
        if k in nw.index and old.target.iloc[i] == GSH:
            for col in cols: old.loc[old.index[i], col] = nw.loc[k, col]
    return old

def wide(long_):
    w = {}
    for _, r in long_.iterrows():
        w.setdefault(r.target, {})[r.species] = f"{r.reference_present}/{r.reference_evaluated}; {r.strain} {'+' if r.focal_present == 1 else '−'}"
    return w

pd.read_csv(IN / 'panel_definition.csv').replace({OLD_NOX: NEW_NOX, OLD_GSH: NEW_GSH, 'gshF;gshA;gshB': 'gshF;gshAB;gshA;gshB'}).to_csv(OUT / 'panel_definition.csv', index=False)
s13 = fix_calls(pd.read_csv(IN / 'strict13_genome_calls_long.csv')); s13.to_csv(OUT / 'strict13_genome_calls_long.csv', index=False)
m14 = fix_calls(pd.read_csv(IN / 'module14_genome_calls_long.csv')); m14.to_csv(OUT / 'module14_genome_calls_long.csv', index=False)
COLS = ['focal_present', 'reference_present', 'reference_evaluated', 'reference_total', 'reference_unresolved', 'reference_prevalence_pct', 'annotation_only_genomes', 'unresolved_genomes']
for name, calls, panel in [('Table3_panel_strict13', s13, 'strict13'), ('recommended_module14', m14, 'module14_recommended')]:
    lname = name + ('_long' if name.startswith('Table3') else '_summary')
    new = summarise(calls, panel); t = patch(pd.read_csv(IN / f'{lname}.csv'), new, ['target', 'species'], COLS); t.to_csv(OUT / f'{lname}.csv', index=False)
    w = pd.read_csv(IN / f'{name}_wide.csv'); ww = wide(new)
    for sp in FOCAL: w.loc[w.target == GSH, sp] = ww[GSH][sp]
    w.to_csv(OUT / f'{name}_wide.csv', index=False)
st = pd.read_csv(IN / 'stats_focal_vs_conspecific_descriptive.csv'); n13 = summarise(s13, 'strict13').set_index(['species', 'target'])
for i, r in st[st.target == GSH].iterrows():
    x = n13.loc[(r.species, r.target)]
    st.loc[i, ['focal_call', 'conspecific_present', 'conspecific_evaluated', 'conspecific_unresolved', 'conspecific_prevalence_pct']] = \
        ['+' if x.focal_present == 1 else '-', x.reference_present, x.reference_evaluated, x.reference_unresolved, x.reference_prevalence_pct]
st.to_csv(OUT / 'stats_focal_vs_conspecific_descriptive.csv', index=False)
qc = pd.read_csv(IN / 'qc_sensitivity_module14.csv'); n14 = summarise(m14, 'module14_recommended').set_index(['species', 'target'])
for i, r in qc[qc.target == GSH].iterrows():
    x = n14.loc[(r.species, r.target)]
    if x.reference_present == r.reference_present: continue          # no call changed in this species
    if r.reference_evaluated != x.reference_evaluated:
        raise SystemExit(f'QC cohort differs from the full cohort for {r.species}; recompute it in the notebook')
    qc.loc[i, ['reference_present', 'prevalence_pct']] = [x.reference_present, x.reference_prevalence_pct]
qc.to_csv(OUT / 'qc_sensitivity_module14.csv', index=False)
gp = pd.read_csv(IN / 'genotype_documented_phenotype_summary.csv')
for i, r in gp.iterrows():
    gp.loc[i, 'strict13_detected'] = int((s13[s13.is_focal & (s13.species == r.species)].call == 1).sum())
gp.to_csv(OUT / 'genotype_documented_phenotype_summary.csv', index=False)
tr = pd.read_csv(IN / 'tree_strict13_calls_long.csv'); look = s13.assign(acc=np.where(s13.is_focal, s13.species.map(FOCAL), s13.accession)).set_index(['acc', 'target']).call
m = tr.target == GSH; tr.loc[m, 'present'] = [look.get((a if not f else FOCAL[sp], GSH), p) for a, f, sp, p in zip(tr[m].accession, tr[m].is_focal, tr[m].species, tr[m].present)]
tr.to_csv(OUT / 'tree_strict13_calls_long.csv', index=False)
print('GshAB genomes:', len(gshab), '| changed strict13 calls:', int((s13.call.fillna(-1) != pd.read_csv(IN / 'strict13_genome_calls_long.csv').call.fillna(-1)).sum()))
