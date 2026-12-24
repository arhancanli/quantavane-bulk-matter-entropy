"""Entropies of a few particles in divided orbitals, and identities for seven atoms. Needs numpy.
Each check has a control, a wrong statement that has to be rejected."""
import itertools, math, sys
import numpy as np
rng = np.random.default_rng(5)
bad = 0
def rep(name, good, info=''):
    global bad
    bad += (not good)
    print(('ok     ' if good else 'FAILED ') + name, info, flush=True)
def ent(M):
    s = np.linalg.svd(M, compute_uv=False) ** 2
    s = s[s > 1e-14]
    return float(-(s * np.log(s)).sum())
def divided(psi, iso, labels, m):
    """psi: amplitudes of one particle for each site; iso[v]: (labels*m) x D, orbitals of site v, m points in each region.
    Returns for each union of regions (entropy - mean of the undivided entropies, number of sites * log 2)."""
    nv, D = psi.ndim, psi.shape[0]
    phi = psi.astype(complex)
    for v in range(nv): phi = np.moveaxis(np.tensordot(iso[v], phi, axes=(1, v)), 0, v)
    full = np.zeros((1 + m,) * (nv * labels), complex)
    for idx in np.ndindex(*phi.shape):
        pos = [0] * (nv * labels)
        for v, x in enumerate(idx): pos[v * labels + x // m] = 1 + x % m
        full[tuple(pos)] += phi[idx]
    pr = {ph: float((abs(phi[tuple(slice(i * m, (i + 1) * m) for i in ph)]) ** 2).sum()) for ph in itertools.product(range(labels), repeat=nv)}
    out = []
    for r in range(1, labels):
        for X in itertools.combinations(range(labels), r):
            ax = [v * labels + i for v in range(nv) for i in X]
            rest = [a for a in range(nv * labels) if a not in ax]
            S = ent(np.transpose(full, ax + rest).reshape((1 + m) ** len(ax), -1))
            E = 0
            for ph, p in pr.items():
                C = [v for v in range(nv) if ph[v] in X]
                if 0 < len(C) < nv: E += p * ent(np.transpose(psi, C + [v for v in range(nv) if v not in C]).reshape(D ** len(C), -1))
            out.append((S - E, nv * math.log(2)))
    return out
def random_iso(labels, m, D, skew):
    A = rng.normal(size=(labels * m, D)) + 1j * rng.normal(size=(labels * m, D))
    A *= np.repeat(np.exp(skew * rng.normal(size=labels)), m)[:, None]
    return np.linalg.qr(A)[0]
g = np.zeros((2, 2, 2)); g[0, 0, 0] = g[1, 1, 1] = 2 ** -.5
b3 = np.eye(3) / 3 ** .5
vals = []
for sk in (0, 1, 3):
    for _ in range(3):
        vals += divided(b3, [random_iso(3, 2, 3, sk) for _ in range(2)], 3, 2)
        vals += divided(g, [random_iso(3, 1, 2, sk) for _ in range(3)], 3, 1)
lo, hi = min(a for a, _ in vals), max(a / b for a, b in vals)
# control: spectrum not flat, the lower bound fails
D, q = 9, .3
psi = np.diag([(1 - q) ** .5] + [(q / (D - 1)) ** .5] * (D - 1))
i1 = np.zeros((2 * D, D)); i2 = np.zeros((2 * D, D))
for a in range(D): i1[a, a] = 1; i2[a + (D if a == 0 else 0), a] = 1
con = divided(psi, [i1, i2], 2, D)
rep('1 bounds for the divided entropies; control with a spectrum that is not flat', lo > -1e-9 and hi <= 1 + 1e-9 and con[0][0] < -.05,
    'in units of the upper bound %.4f to %.4f, %d cases; control %.4f' % (min(a / b for a, b in vals), hi, len(vals), con[0][0]))

h = lambda x: -x * math.log(x) - (1 - x) * math.log(1 - x)
def three(lam):          # quasifree state, a quarter of every overlap integral in each of three parts
    S = [sum(h(j * x / 4) for x in lam) for j in (1, 2, 3)]
    return 3 * S[0] - 3 * S[1] + S[2]
r = [three([e, .3 * e, .01 * e]) / (1.31 * e) for e in (1e-3, 1e-5)]
rep('2 combination of three parts for small density; control with another constant', abs(r[1] - .75 * math.log(4 / 3)) < 1e-4 and abs(r[1] - math.log(4 / 3)) > .05
    and all(three(list(rng.uniform(1e-6, .2, 4))) > 0 for _ in range(50)), '%.6f %.6f, limit %.6f' % (r[0], r[1], .75 * math.log(4 / 3)))

# seven atoms A B C G D E F of three regions a = ABGD, b = BCGE, c = ACGF, exact
def lin(*t):
    d = {}
    for c, X in t:
        X = frozenset(X); d[X] = d.get(X, 0) + c
    return {k: v for k, v in d.items() if v and k}
def total(ab, bc, ca, x, y, z, xyz): return ((1, ab), (1, bc), (1, ca), (-1, x), (-1, y), (-1, z), (-1, xyz))
want = lin(*total('ABGD', 'BCGE', 'ACGF', 'A', 'B', 'C', 'ABCGDEF'))
inst = total('AGB', 'BC', 'AGC', 'AG', 'B', 'C', 'ABCG')
ssa = [((1, 'ABGD'), (1, 'ABCG'), (-1, 'ABG'), (-1, 'ABCGD')), ((1, 'BCGE'), (1, 'ABCGD'), (-1, 'BCG'), (-1, 'ABCGDE')),
       ((1, 'ACGF'), (1, 'ABCGDE'), (-1, 'ACG'), (-1, 'ABCGDEF')), ((1, 'BCG'), (1, 'AG'), (-1, 'BC'), (-1, 'A'))]
got = lin(*inst, *[t for s in ssa for t in s])
part = lin(*inst, *[t for s in ssa[:3] for t in s])
rep('3.1 one instance and four further terms give the combination; control with three terms', got == want and part != want)
f = {(1, 0, 1): (1, 0, 0, 1), (1, 1, 0): (0, 1, 0, 1), (0, 1, 1): (0, 0, 1, 1), (0, 0, 0): (0, 0, 0, 0)}
f.update({x: (0, 0, 0, 1) for x in itertools.product((0, 1), repeat=3) if x not in f})
dist = lambda x, y: sum(a != b for a, b in zip(x, y))
contr = lambda f: all(dist(f[x], f[y]) <= dist(x, y) for x in f for y in f)
w = dict(f); w[(1, 1, 1)] = (1, 1, 1, 1)
rep('3.2 the map of the atoms does not increase distances; control with one changed value', contr(f) and not contr(w))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d FAILED' % bad)
sys.exit(bad > 0)
