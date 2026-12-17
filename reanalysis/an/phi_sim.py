"""Check PHI false-positive rate (clonal) and power (recombinant mosaic) on simulated data."""
import sys, pathlib, numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from phi import phi_test
def tree(n, rng):
    # random coalescent topology with exponential branch lengths: returns list of (child, parent, length)
    nodes = list(range(n)); nxt = n; edges = []; t = {i: 0.0 for i in range(n)}; now = 0.0
    while len(nodes) > 1:
        k = len(nodes); now += rng.exponential(2 / (k * (k - 1)))
        a, b = rng.choice(len(nodes), 2, replace=False)
        x, y = nodes[a], nodes[b]
        for c in (x, y): edges.append((c, nxt, now - t[c]))
        t[nxt] = now; nodes = [z for i, z in enumerate(nodes) if i not in (a, b)] + [nxt]; nxt += 1
    return edges, nxt - 1
def evolve(n, L, theta, rng):
    edges, root = tree(n, rng)
    seq = {root: rng.integers(0, 4, L)}
    ch = {}
    for c, p, l in edges: ch.setdefault(p, []).append((c, l))
    stack = [root]
    while stack:
        p = stack.pop()
        for c, l in ch.get(p, []):
            s = seq[p].copy(); m = rng.random(L) < 0.75 * (1 - np.exp(-4 / 3 * theta * l))
            s[m] = rng.integers(0, 4, m.sum()); seq[c] = s; stack.append(c)
    return np.array([seq[i] for i in range(n)])
rng = np.random.default_rng(7)
out = []
def tostr(A): return [''.join('ACGT'[x] for x in r) for r in A]
for label, nseg in [('clonal', 1), ('recombinant, 4 segments', 4)]:
    ps = []
    for rep in range(100):
        L = 1200; seg = L // nseg
        A = np.hstack([evolve(31, seg, 0.02, rng) for _ in range(nseg)])
        ps.append(phi_test(tostr(A), seed=rep)['p'])
    ps = np.array(ps); print(label, 'fraction p<0.05:', (ps < 0.05).mean())
    out.append(dict(scenario=label, n_alignments=100, n_sequences=31, length_bp=1200, theta=0.02,
                    significant_p_below_0_05=int((ps < 0.05).sum()), fraction=(ps < 0.05).mean()))
pd.DataFrame(out).to_csv(pathlib.Path(__file__).resolve().parent / 'bg/phi_sim.csv', index=False)
