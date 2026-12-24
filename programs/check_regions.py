"""Tests of formulas about entropies of divided systems. Needs numpy. Each test has a control that has to be rejected."""
import itertools, sys
import numpy as np
rng = np.random.default_rng(5)
bad = 0
def rep(name, good, info=''):
    global bad
    bad += (not good)
    print(('ok     ' if good else 'FAILED ') + name, info, flush=True)
def H(r):
    w = np.linalg.eigvalsh(r); w = w[w > 1e-14]
    return float(-(w * np.log(w)).sum())
h = lambda q: 0. if q <= 0 or q >= 1 else float(-q * np.log(q) - (1 - q) * np.log(1 - q))
# 1. tables on 8 cells (functions of the number k of cells): sum of the entropies of the cells against 4 times the mean over random unions
N = 8
sub = [k for k in range(N + 1) for _ in itertools.combinations(range(N), k)]
def ratio(f): return N * f(1) / (4 * np.mean([f(k) for k in sub]))
mono = lambda f: all(f(a) + f(b) + f(c) + f(a + b + c) <= f(a + b) + f(a + c) + f(b + c) + 1e-12
                     for a in range(1, N) for b in range(1, N) for c in range(1, N) if a + b + c <= N)
good_ok = [(mono(f), ratio(f)) for f in (lambda k: k * (N - k), lambda k: min(k, N - k))]
ghz = lambda k: float(0 < k < N)
one = lambda k: h(k / N)
rep('1 sum of small entropies; control: two tables without monogamy', all(m and x <= 1 + 1e-12 for m, x in good_ok) and
    not mono(ghz) and not mono(one) and ratio(ghz) > 1 and ratio(one) > 1, ' '.join('%.3f' % x for x in [*[x for _, x in good_ok], ratio(ghz), ratio(one)]))
# 2. lower bound of mutual information by one covariance, with the logarithmic mean; random states on 3 x 3, half of them with a nearly empty mode
lm = lambda x, y: x if abs(x - y) < 1e-12 * max(x, y) else (x - y) / np.log(x / y)
def pair(near, d=3, k=3):
    g = rng.normal(size=(d * k, rng.integers(1, 5))) + 1j * rng.normal(size=(d * k, 1))
    if near: g[k:] *= 10. ** -rng.integers(1, 5)
    r = g @ g.conj().T; r /= np.trace(r).real; R = r.reshape(d, k, d, k)
    a, b = np.einsum('ikjk->ij', R), np.einsum('ikil->kl', R)
    t = np.zeros((d, d), complex); t[0, 1:] = rng.normal(size=d - 1) + 1j * rng.normal(size=d - 1)
    if not near: t = t + rng.normal(size=(d, d))
    t = t - np.trace(a @ t) * np.eye(d)
    u, s, v = np.linalg.svd(np.einsum('ikjl,ji->kl', R, t))          # the best operator of norm 1 on the other side gives the sum of s
    return H(a) + H(b) - H(r), s.sum() ** 2 / (2 * lm(np.trace(a @ t @ t.conj().T).real, np.trace(a @ t.conj().T @ t).real))
P = [pair(i % 2) for i in range(400)]
rep('2 lower bound of mutual information; control: 20 times the bound', all(I >= L - 1e-10 for I, L in P) and sum(I < 20 * L for I, L in P) > 100,
    'largest bound/I %.3f' % max(L / I for I, L in P if I > 1e-9))
# 3. two particles with a pair of maximally entangled spins, each spread over m cells: entropies of all unions of cells
def spread(q):
    m = q.shape[1]; tab = {}
    for X in range(2 ** m):
        M = {}
        for x, y, s in itertools.product(range(m), range(m), range(2)):
            i = (x, s) if X >> x & 1 else (-1, -1), (y, s) if X >> y & 1 else (-1, -1)
            o = (x, s) if not X >> x & 1 else (-1, -1), (y, s) if not X >> y & 1 else (-1, -1)
            M[i, o] = np.sqrt(q[0][x] * q[1][y] / 2)
        A, B = sorted({k[0] for k in M}), sorted({k[1] for k in M}); T = np.zeros((len(A), len(B)))
        for (i, o), z in M.items(): T[A.index(i), B.index(o)] = z
        a, b = [min(1., sum(q[j][x] for x in range(m) if X >> x & 1)) for j in (0, 1)]
        tab[X] = H(T @ T.T), (a * (1 - b) + b * (1 - a)) * np.log(2), h(a) + h(b)
    return tab
err, con = 0, 1e9
for m in (3, 4):
    t = spread(rng.dirichlet([1] * m, 2)); err = max(err, max(abs(x - y - z) for x, y, z in t.values()))
    if m == 3: w = min((t[1][2] + t[2][2] - t[4][2]) / 2, (t[1][2] + t[4][2] - t[2][2]) / 2, (t[2][2] + t[4][2] - t[1][2]) / 2)
I3 = 3 * h(.25) - 3 * h(.5) + h(.75)
rep('3 entropies of spread particles, and the weights for three cells; control: four cells', err < 1e-12 and w >= -1e-12 and I3 > .1, '%.1e %.3f %.3f' % (err, w, I3))
# 4. an identity of three matrices, and the levels in a trace
def boost(r, z): return np.array([[np.cosh(z / 2), r * np.sinh(z / 2)], [np.sinh(z / 2) / r, np.cosh(z / 2)]])
def rot(r, th): return np.array([[np.cos(th), r * np.sin(th)], [-np.sin(th) / r, np.cos(th)]])
r1, r2 = .7, 1.9; tau = np.log(r2 / r1); half = 1j * np.pi / 2
lhs = boost(r2, half) @ boost(r1, -2 * half) @ boost(r2, half)
e4, c4 = abs(lhs - rot(r2, 1j * tau)).max(), abs(lhs - rot(r2, 2j * tau)).max()
lev = lambda n: sorted((abs(j) + 2 * k, j) for j in range(-n, n + 1) for k in range(n + 1) if abs(j) + 2 * k <= n)
fac = lambda n: sorted((a + b, a - b) for a in range(n + 1) for b in range(n + 1) if a + b <= n)
rep('4 identity of matrices, and the levels up to 12; control: twice the angle', e4 < 1e-12 and c4 > .1 and lev(12) == fac(12), '%.1e %.2f %d' % (e4, c4, len(lev(12))))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d FAILED' % bad)
sys.exit(bad > 0)
