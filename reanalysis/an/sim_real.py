"""Check the codon-model implementation on the real gene trees of each species.

For every species and DNA-repair gene the M0 fit to the real alignment supplies the tree, kappa and omega. Three
alignments of the same length are simulated on that tree with one omega for all branches, and each is analysed exactly
as the real data (neighbour-joining tree from the simulated sequences, M0 and the two-ratio model). This measures bias
on the short Lpb. plantarum branches and the false-positive rate of the terminal/internal likelihood-ratio test.
The real alignment is also refitted from three different starting points to check convergence; the simulations use
the M0 fit (tree, kappa, omega) with the highest likelihood among these starts."""
import sys, copy, json, pathlib, numpy as np, pandas as pd, concurrent.futures as cf, warnings
S = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(S / 'an'))
from codon import Model, fit2, simulate
from dnds import codon_alignment
SP = ['L. delbrueckii', 'L. plantarum', 'L. rhamnosus']
STARTS = [(2.0, 0.1, 0.0), (1.0, 0.01, 0.5), (5.0, 0.5, 0.5)]   # kappa, omega, sd of log branch-length perturbation
NREP = 3
def job(a):
    warnings.filterwarnings('ignore'); sp, gene, ca, seed = a
    rng = np.random.default_rng(seed); L = len(ca[0]) // 3
    conv = []; best = None
    for i, (k0, w0, sd) in enumerate(STARTS):
        m = Model(ca); m.t = m.t * np.exp(rng.normal(0, sd, len(m.t))) if sd else m.t
        m.fit(kappa=k0, omega=w0)
        if best is None or m.ll > best.ll:      # independent copy of the best M0 fit; fit2 below changes m.t
            best = copy.deepcopy(m)
        r2 = fit2(m)
        conv.append(dict(species=sp, gene=gene, start=i + 1, start_kappa=k0, start_omega=w0, branch_perturbation_sd=sd,
                         lnL_M0=m.ll, omega_M0=m.omega, lnL_2ratio=r2['lnL2'], omega_internal=r2['omega_internal'], omega_terminal=r2['omega_terminal']))
    sims = []
    for rep in range(NREP):
        sim = simulate(best, best.kappa, best.omega, L, rng)
        ms = Model(sim).fit(); r2 = fit2(ms)
        sims.append(dict(species=sp, gene=gene, replicate=rep + 1, n_codons=L, true_omega=best.omega, true_kappa=best.kappa,
                         tree_length=best.t.sum(), omega_M0=ms.omega, omega_internal=r2['omega_internal'], omega_terminal=r2['omega_terminal'],
                         LRT_2ratio=2 * (r2['lnL2'] - ms.ll), terminal_length=r2['terminal_length'], internal_length=r2['internal_length']))
    return conv, sims
if __name__ == '__main__':
    jobs = []; seed = 20261217
    for sp in SP:
        d = json.load(open(S / f'an/orth_{sp.split()[1]}.json'))
        for k, v in d.items():
            names, ca = codon_alignment(v['cds']); seed += 1; jobs.append((sp, k.split('|')[1], ca, seed))
    conv, sims = [], []
    with cf.ProcessPoolExecutor(10) as ex:
        for c, s_ in ex.map(job, jobs): conv += c; sims += s_; print(c[0]['species'], c[0]['gene'], flush=True)
    pd.DataFrame(conv).to_csv(S / 'an/codon_convergence.csv', index=False)
    pd.DataFrame(sims).to_csv(S / 'an/codon_sim_real_trees.csv', index=False)
