"""Pairwise homoplasy index (PHI; Bruen, Philippe & Bryant 2006) with a permutation test.
Gaps and ambiguous bases are treated as missing data; columns with missing data in more than half of the
sequences are removed. Parsimony-informative sites are kept (at least two states each present in >=2
sequences); each pair of sites is scored on the sequences that have data at both sites. Incompatibility of two sites is the number of
independent cycles in their state-pair graph (edges - vertices + components); for two biallelic sites
this is the four-gamete test. PHI is the mean incompatibility over pairs of informative sites that are
at most k informative sites apart, with k equivalent to a 100-bp window (k = round(100 * n_inf / L), min 1).
The p value comes from 1000 random permutations of the order of informative sites (low PHI = recombination
signal, because nearby sites are more compatible than distant ones)."""
import numpy as np
W, NPERM = 100, 1000
def informative(seqs):
    A = np.array([list(s) for s in seqs])
    P = np.isin(A, list('ACGT'))
    ok = P.mean(axis=0) >= 0.5
    A = A[:, ok]; P = P[:, ok]; L = A.shape[1]
    keep, cols = [], []
    for j in range(L):
        u, c = np.unique(A[P[:, j], j], return_counts=True)
        if (c >= 2).sum() >= 2:
            m = {x: i for i, x in enumerate(u)}
            cols.append(np.array([m.get(x, -1) if P[i, j] else -1 for i, x in enumerate(A[:, j])])); keep.append(j)
    return (np.array(cols).T if cols else np.zeros((len(seqs), 0), int)), L
def incompat_matrix(X):
    n = X.shape[1]; M = np.zeros((n, n))
    ns = X.max(axis=0) + 1
    bi = np.where(ns == 2)[0]
    if len(bi):
        B = (X[:, bi] == 1).astype(np.int64); C = (X[:, bi] == 0).astype(np.int64)
        n11 = B.T @ B; n10 = B.T @ C; n01 = C.T @ B; n00 = C.T @ C
        M[np.ix_(bi, bi)] = ((n11 > 0) & (n10 > 0) & (n01 > 0) & (n00 > 0)).astype(float)
    multi = np.where(ns > 2)[0]
    for i in multi:
        for j in range(n):
            if j == i: continue
            pairs = {(a, b) for a, b in zip(X[:, i], X[:, j]) if a >= 0 and b >= 0}
            par = {}
            def f(x):
                while par[x] != x: x = par[x]
                return x
            for a, b in pairs:
                par.setdefault(('a', a), ('a', a)); par.setdefault(('b', b), ('b', b))
                ra, rb = f(('a', a)), f(('b', b))
                if ra != rb: par[ra] = rb
            comps = len({f(x) for x in par})
            M[i, j] = M[j, i] = len(pairs) - len(par) + comps
    np.fill_diagonal(M, 0)
    return M
def phi_test(seqs, seed=1, nperm=NPERM):
    X, L = informative(seqs); n = X.shape[1]
    if n < 4: return dict(n_informative=n, length=L, k=np.nan, phi=np.nan, p=np.nan)
    k = max(1, int(round(W * n / L)))
    I, J = [], []
    for d in range(1, k + 1):
        I += list(range(n - d)); J += list(range(d, n))
    I, J = np.array(I), np.array(J)
    M = incompat_matrix(X)
    obs = M[I, J].mean()
    rng = np.random.default_rng(seed)
    perm = np.array([M[p[I], p[J]].mean() for p in (rng.permutation(n) for _ in range(nperm))])
    p = ((perm <= obs).sum() + 1) / (nperm + 1)
    return dict(n_informative=n, length=L, k=k, phi=obs, phi_perm_mean=perm.mean(), p=p)
