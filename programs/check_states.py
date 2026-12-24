"""Two checks with random vectors in small dimensions. Needs numpy. Each check has a control that has to be rejected."""
import itertools, sys
import numpy as np
rng = np.random.default_rng(7)
bad = 0
def rep(name, good, info=''):
    global bad
    bad += (not good)
    print(('ok     ' if good else 'FAILED ') + name, info, flush=True)
def ent(t, ax):
    rest = [a for a in range(t.ndim) if a not in ax]
    s = np.linalg.svd(np.transpose(t, list(ax) + rest).reshape(int(np.prod([t.shape[a] for a in ax], dtype=int)), -1), compute_uv=False) ** 2
    s = s[s > 1e-14]
    return float(-(s * np.log(s)).sum())
def vec(*d):
    x = rng.normal(size=d) + 1j * rng.normal(size=d)
    return x / np.linalg.norm(x)
# 1. omega on three modes (dimension 3) and three remainders (dimension 2); psi on three qubits; the new vector is psi x omega,
#    mode v of the new vector is (qubit v, copy of the old mode v). A region takes whole new modes.
om, psi = vec(3, 3, 3, 2, 2, 2), vec(2, 2, 2)
new = np.multiply.outer(psi, om)             # axes 0-2 qubits, 3-5 modes, 6-8 remainders
err, con = 0, 0
for r in (1, 2):
    for X in itertools.combinations(range(3), r):
        for Y in itertools.chain.from_iterable(itertools.combinations(range(3), s) for s in range(4)):
            old = ent(om, [*X, *[3 + y for y in Y]])
            err = max(err, abs(ent(new, [*X, *[3 + x for x in X], *[6 + y for y in Y]]) - old - ent(psi, X)))
            con = max(con, abs(ent(new, [*X, *[6 + y for y in Y]]) - old - ent(psi, X)))
rep('1 entropies add for regions that take whole modes; control with divided modes', err < 1e-10 and con > .1, '%.1e %.3f' % (err, con))
# 2. mean purity after projecting one factor on a random vector
dv, dx, dy = 6, 3, 4
v = vec(dv, dx, dy)
u = rng.normal(size=(40000, dv)) + 1j * rng.normal(size=(40000, dv)); u /= np.linalg.norm(u, axis=1)[:, None]
ph = np.einsum('kv,vxy->kxy', u.conj(), v) * dv ** .5
s = np.einsum('kxy,kzy->kxz', ph, ph.conj()); pur = (abs(s) ** 2).sum((1, 2)).mean()
rx = np.einsum('vxy,vzy->xz', v, v.conj()); ry = np.einsum('vxy,vxz->yz', v, v.conj())
px, py = (abs(rx) ** 2).sum(), (abs(ry) ** 2).sum()
rep('2 mean purity (sampled); control with one of the two terms', abs(pur / (dv / (dv + 1) * (px + py)) - 1) < .02 and abs(pur / (dv / (dv + 1) * px) - 1) > .2,
    '%.4f %.4f' % (pur, dv / (dv + 1) * (px + py)))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d FAILED' % bad)
sys.exit(bad > 0)
