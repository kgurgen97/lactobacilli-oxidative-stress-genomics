"""Lab. delbrueckii omega within the genomes nearest to the subsp. lactis reference (descriptive ANI grouping),
for the ten DNA-repair genes and the 418 background core genes; compared with the full cohorts of the other two species."""
import sys, json, pathlib, numpy as np, pandas as pd, concurrent.futures as cf
from scipy.stats import wilcoxon
S = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(S/'an'))
from dnds import pairwise, omega
A = pd.read_csv(S.parent/'paper1_results/paper1_publication_final/L_delbrueckii_subspecies_composition.csv')
near = A.loc[A.groupby('query_accession').ANI.idxmax()].set_index('query_accession').reference_group.str.split(' \\(').str[0]
lactis = sorted(near[near == 'subsp. lactis'].index)
print('genomes nearest to subsp. lactis:', len(lactis), 'IAHAHI' in lactis)
def bg_job(x):
    gid, names, aln = x
    idx = [i for i, n in enumerate(names) if n in lactis]
    dn, ds = pairwise([aln[i] for i in idx])
    w, nv, n0 = omega(dn, ds)
    return gid, w, nv
if __name__ == '__main__':
    rows = []
    for f in sorted((S/'an/pw').glob('delbrueckii_*.npz')):
        z = np.load(f, allow_pickle=True); names = list(z['names'])
        idx = [i for i, n in enumerate(names) if n in lactis]
        w, nv, n0 = omega(z['dn'], z['ds'], idx)
        wa, nva, _ = omega(z['dn'], z['ds'])
        rows.append(dict(gene=f.stem.split('_')[1], n_genomes=len(idx), omega_lactis_group=w, valid_pairs=nv, omega_full_cohort=wa))
    rep = pd.DataFrame(rows)
    core = {g['id']: g['repair_gene'] for g in json.load(open(S/'an/bg/core_genes.json'))}
    al = json.load(open(S/'an/bg/core_alignments.json'))
    jobs = [(k.split('|')[0], v['names'], v['aln']) for k, v in al.items() if k.endswith('L. delbrueckii') and not core[k.split('|')[0]]]
    with cf.ProcessPoolExecutor(10) as ex: res = list(ex.map(bg_job, jobs, chunksize=4))
    bgl = pd.DataFrame(res, columns=['core_id', 'omega_lactis_group', 'valid_pairs'])
    bgl.loc[bgl.valid_pairs < 30, 'omega_lactis_group'] = np.nan
    bg = pd.read_csv(S/'an/bg/bg_dnds.csv'); bg = bg[bg.core_id.map(lambda x: not core[x])]
    bg.loc[bg.n_valid_pairs < 30, 'omega'] = np.nan
    B = bg.pivot(index='core_id', columns='species', values='omega').join(bgl.set_index('core_id').omega_lactis_group)
    R = pd.read_csv(S/'an/dnds_sensitivity.csv').query("analysis == 'primary'").pivot(index='gene', columns='species', values='omega').join(rep.set_index('gene').omega_lactis_group)
    out = []
    for name, D in [('DNA repair', R), ('background', B)]:
        for other in ['L. plantarum', 'L. rhamnosus']:
            d = D[['omega_lactis_group', other]].dropna()
            out.append(dict(gene_set=name, comparison=f'delbrueckii lactis group vs {other}', n_genes=len(d),
                            median_lactis_group=d.omega_lactis_group.median(), median_other=d[other].median(),
                            lactis_group_higher_pct=(d.omega_lactis_group > d[other]).mean() * 100, wilcoxon_p=wilcoxon(d.omega_lactis_group, d[other]).pvalue))
        d = D[['omega_lactis_group', 'L. delbrueckii']].dropna()
        out.append(dict(gene_set=name, comparison='delbrueckii lactis group vs full delbrueckii cohort', n_genes=len(d),
                        median_lactis_group=d.omega_lactis_group.median(), median_other=d['L. delbrueckii'].median(),
                        lactis_group_higher_pct=(d.omega_lactis_group > d['L. delbrueckii']).mean() * 100, wilcoxon_p=wilcoxon(d.omega_lactis_group, d['L. delbrueckii']).pvalue))
    out = pd.DataFrame(out); pd.set_option('display.width', 250)
    print(rep.round(4).to_string()); print(out.to_string())
    (S/'extra').mkdir(exist_ok=True)
    pd.DataFrame({'genome': lactis}).to_csv(S/'an/bg/lactis_group.csv', index=False)
    rep.round(5).to_csv(S/'an/bg/subsp_repair.csv', index=False); bgl.round(5).to_csv(S/'an/bg/subsp_bg.csv', index=False); out.to_csv(S/'an/bg/subsp_tests.csv', index=False)
