import pathlib
"""GY94 M0 codon model (F3x4) with maximum-likelihood branch lengths on a neighbour-joining tree."""
import itertools, numpy as np
from scipy.optimize import minimize, minimize_scalar
B = 'TCAG'
CODONS_ALL = [''.join(c) for c in itertools.product(B, repeat=3)]
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODE = dict(zip(CODONS_ALL, AA))
SENSE = [c for c in CODONS_ALL if CODE[c] != '*']
IDX = {c: i for i, c in enumerate(SENSE)}
NC = len(SENSE)
PUR = set('AG')
# single-nucleotide neighbours: transition flag and synonymy flag
TS = np.zeros((NC, NC)); NS = np.zeros((NC, NC)); ADJ = np.zeros((NC, NC), bool); POSNUC = []
for i, a in enumerate(SENSE):
    for j, b in enumerate(SENSE):
        d = [k for k in range(3) if a[k] != b[k]]
        if len(d) == 1:
            k = d[0]; ADJ[i, j] = True
            TS[i, j] = ({a[k], b[k]} <= PUR) or ({a[k], b[k]} <= set('CT'))
            NS[i, j] = CODE[a] != CODE[b]

def f3x4(aln):
    f = np.ones((3, 4))
    for s in aln:
        for k in range(0, len(s), 3):
            c = s[k:k + 3]
            if c in IDX:
                for p in range(3): f[p, B.index(c[p])] += 1
    f /= f.sum(1, keepdims=True)
    pi = np.array([f[0, B.index(c[0])] * f[1, B.index(c[1])] * f[2, B.index(c[2])] for c in SENSE])
    return pi / pi.sum()

def eig(kappa, omega, pi):
    Q = ADJ * pi[None, :] * np.where(TS, kappa, 1.0) * np.where(NS, omega, 1.0)
    np.fill_diagonal(Q, -Q.sum(1))
    Q /= -(pi * np.diag(Q)).sum()          # branch length = expected substitutions per codon
    sq = np.sqrt(pi); Sm = sq[:, None] * Q / sq[None, :]
    lam, U = np.linalg.eigh((Sm + Sm.T) / 2)
    return lam, U / sq[:, None], U.T * sq[None, :]

def pmat(e, t):
    lam, L, R = e
    return np.clip((L * np.exp(lam * t)) @ R, 0, None)

def nj(D, names):
    """Neighbour joining; returns edges (parent, child, length) of an unrooted tree, nodes are ints."""
    D = D.copy(); nodes = list(range(len(names))); nxt = len(names); edges = []
    while len(nodes) > 3:
        n = len(nodes); r = D.sum(1)
        M = (n - 2) * D - r[:, None] - r[None, :]; np.fill_diagonal(M, np.inf)
        i, j = np.unravel_index(np.argmin(M), M.shape)
        li = 0.5 * D[i, j] + (r[i] - r[j]) / (2 * (n - 2)); lj = D[i, j] - li
        edges += [(nxt, nodes[i], max(li, 1e-6)), (nxt, nodes[j], max(lj, 1e-6))]
        dn = 0.5 * (D[i] + D[j] - D[i, j])
        keep = [k for k in range(n) if k not in (i, j)]
        D = np.vstack([np.hstack([D[np.ix_(keep, keep)], dn[keep][:, None]]), np.append(dn[keep], 0)[None, :]])
        nodes = [nodes[k] for k in keep] + [nxt]; nxt += 1
    a, b, c = nodes
    la = max(0.5 * (D[0, 1] + D[0, 2] - D[1, 2]), 1e-6); lb = max(D[0, 1] - la, 1e-6); lc = max(D[0, 2] - la, 1e-6)
    root = nxt
    edges += [(root, a, la), (root, b, lb), (root, c, lc)]
    return edges, root

class Model:
    def __init__(self, aln):
        self.n = len(aln); L = len(aln[0]) // 3
        cols = []
        for k in range(L):
            cols.append(tuple(IDX.get(s[3 * k:3 * k + 3], -1) for s in aln))
        pats, counts = np.unique(np.array(cols), axis=0, return_counts=True)
        self.w = counts.astype(float); P = len(pats)
        self.tips = []
        for t in range(self.n):
            x = np.zeros((P, NC)); c = pats[:, t]
            x[c < 0] = 1.0; x[np.arange(P)[c >= 0], c[c >= 0]] = 1.0
            self.tips.append(x)
        self.pi = f3x4(aln)
        # p-distance tree
        D = np.zeros((self.n, self.n))
        for i in range(self.n):
            for j in range(i + 1, self.n):
                a, b = aln[i], aln[j]
                ok = [(a[q], b[q]) for q in range(len(a)) if a[q] in 'ACGT' and b[q] in 'ACGT']
                p = sum(x != y for x, y in ok) / max(len(ok), 1)
                D[i, j] = D[j, i] = -0.75 * np.log(max(1 - 4 * p / 3, 1e-6)) * 3   # per codon
        self.edges, self.root = nj(D, list(range(self.n)))
        self.t = np.array([e[2] for e in self.edges])
        self.children = {}
        for k, (p, c, _) in enumerate(self.edges): self.children.setdefault(p, []).append((c, k))
        order = []
        def post(v):
            for c, _ in self.children.get(v, []): post(c)
            order.append(v)
        post(self.root); self.order = [v for v in order if v in self.children]

    def loglik(self, kappa, omega, t=None, e=None):
        t = self.t if t is None else t
        e = eig(kappa, omega, self.pi) if e is None else e
        part = {}; scale = np.zeros(len(self.w))
        for v in self.order:
            acc = None
            for c, k in self.children[v]:
                x = self.tips[c] if c < self.n else part.pop(c)
                y = x @ pmat(e, t[k]).T
                acc = y if acc is None else acc * y
            m = acc.max(1, keepdims=True); acc /= m; scale += np.log(m[:, 0])
            part[v] = acc
        lk = part[self.root] @ self.pi
        return float((self.w * (np.log(lk) + scale)).sum())

    def fit(self, kappa=2.0, omega=0.1, rounds=6, tol=0.01):
        self.t = np.maximum(self.t, 1e-6); old = -np.inf
        for _ in range(rounds):
            r = minimize(lambda x: -self.loglik(np.exp(x[0]), np.exp(x[1])), [np.log(kappa), np.log(omega)],
                         method='L-BFGS-B', bounds=[(np.log(0.1), np.log(50)), (np.log(1e-4), np.log(10))])
            kappa, omega = np.exp(r.x)
            e = eig(kappa, omega, self.pi)
            for k in range(len(self.t)):
                def f(lt):
                    tt = self.t.copy(); tt[k] = np.exp(lt); return -self.loglik(kappa, omega, tt, e)
                rr = minimize_scalar(f, bounds=(np.log(1e-8), np.log(3)), method='bounded', options={'xatol': 1e-3})
                self.t[k] = np.exp(rr.x)
            ll = self.loglik(kappa, omega)
            if ll - old < tol: break
            old = ll
        self.kappa, self.omega, self.ll = kappa, omega, ll
        return self

    def profile(self, omegas):
        """logL at fixed omega, re-optimising kappa and a tree-length multiplier."""
        t0 = self.t.copy(); out = []
        for w in omegas:
            r = minimize(lambda x: -self.loglik(np.exp(x[0]), w, t0 * np.exp(x[1])), [np.log(self.kappa), 0.0],
                         method='L-BFGS-B', bounds=[(np.log(0.1), np.log(50)), (-3, 3)])
            out.append(-r.fun)
        return np.array(out)

def simulate(model, kappa, omega, L, rng):
    e = eig(kappa, omega, model.pi)
    seq = {model.root: rng.choice(NC, size=L, p=model.pi)}
    for v in reversed(model.order):
        for c, k in model.children[v]:
            P = pmat(e, model.t[k]); P /= P.sum(1, keepdims=True)
            cum = P.cumsum(1); u = rng.random(L)
            seq[c] = (u[:, None] > cum[seq[v]]).sum(1).clip(0, NC - 1)
    return [''.join(SENSE[i] for i in seq[t]) for t in range(model.n)]


def loglik2(model, kappa, w_int, w_ext, t=None):
    """Two-ratio model: separate omega for terminal and internal branches."""
    t = model.t if t is None else t
    e = {0: eig(kappa, w_int, model.pi), 1: eig(kappa, w_ext, model.pi)}
    part = {}; scale = np.zeros(len(model.w))
    for v in model.order:
        acc = None
        for c, k in model.children[v]:
            x = model.tips[c] if c < model.n else part.pop(c)
            y = x @ pmat(e[int(c < model.n)], t[k]).T
            acc = y if acc is None else acc * y
        m = acc.max(1, keepdims=True); acc /= m; scale += np.log(m[:, 0]); part[v] = acc
    return float((model.w * (np.log(part[model.root] @ model.pi) + scale)).sum())

def fit2(model, rounds=4, tol=0.01):
    k, wi, we = model.kappa, model.omega, model.omega; old = -np.inf
    for _ in range(rounds):
        r = minimize(lambda x: -loglik2(model, *np.exp(x)), np.log([k, wi, we]), method='L-BFGS-B',
                     bounds=[(np.log(0.1), np.log(50)), (np.log(1e-4), np.log(10)), (np.log(1e-4), np.log(10))])
        k, wi, we = np.exp(r.x)
        for j in range(len(model.t)):
            def f(lt):
                tt = model.t.copy(); tt[j] = np.exp(lt); return -loglik2(model, k, wi, we, tt)
            model.t[j] = np.exp(minimize_scalar(f, bounds=(np.log(1e-8), np.log(3)), method='bounded', options={'xatol': 1e-3}).x)
        ll = loglik2(model, k, wi, we)
        if ll - old < tol: break
        old = ll
    tip = np.array([c < model.n for _, c, _ in model.edges])
    return dict(kappa2=k, omega_internal=wi, omega_terminal=we, lnL2=ll,
                internal_length=model.t[~tip].sum(), terminal_length=model.t[tip].sum())
