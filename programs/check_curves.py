"""Integer checks of a linear form on set functions, and of shortest matchings of points on a circle. Standard library only.
Each check has a control, a wrong statement that has to be rejected."""
import itertools, math, random, sys
random.seed(11)
bad = 0
def rep(name, good, info=''):
    global bad
    bad += (not good)
    print(('ok     ' if good else 'FAILED ') + name, info, flush=True)

def form(l):
    """coefficients of the form, every region written without the label a1"""
    k = (l - 1) // 2
    A = ['a1', 'a2', 'a3']
    L = frozenset(A + ['e%d' % c for c in range(l)])
    M = [frozenset('e%d' % ((m + 1 + 2 * i) % l) for i in range(k)) for m in range(l)]
    T = [(1 if r == 2 else -1, M[m] | set(al)) for m in range(l) for r in (1, 2) for al in itertools.combinations(A, r)]
    T.append((-1, frozenset(A)))
    return L, [(c, frozenset(X) if 'a1' not in X else L - X) for c, X in T]

def components(X, clusters):
    out, used = [], set()
    for t in clusters:
        if t <= X:
            out.append(tuple(sorted(t))); used |= t
    return out + [(x,) for x in sorted(X - used)]

def sums(T, clusters):
    s = {}
    for c, X in T:
        for w in components(X, clusters):
            s[w] = s.get(w, 0) + c
    return {w: v for w, v in s.items() if v}

def cells(X, clusters):
    return frozenset(X) | {'b%d' % (i + 1) for i, t in enumerate(clusters) if t <= X}

for l in (3, 5, 7, 9):
    L, T = form(l)
    for f in (1, 2):
        cl = [frozenset({'a2', 'e0'}), frozenset({'a3', 'e1'})][:f]
        wrong = [(-c if i == 0 else c, X) for i, (c, X) in enumerate(T)]
        rep('1.1 l=%d f=%d: all component sums are zero; with one changed sign they are not' % (l, f), not sums(T, cl) and bool(sums(wrong, cl)))
        three = sums(T, [frozenset({'a2', 'a3', 'e0'})])
        rep('1.2 l=%d f=%d: a cluster of three has the sum -1' % (l, f), three.get(('a2', 'a3', 'e0')) == -1, three)
        V = sorted(L) + ['b%d' % (i + 1) for i in range(f)]
        reg = [(c, cells(X, cl)) for c, X in T]
        pairs = {(u, v): s for u, v in itertools.combinations(V, 2) if (s := sum(c for c, r in reg if (u in r) != (v in r)))}
        expect = {('a3', 'b1'): 2} if f == 1 else {('a3', 'b1'): 2, ('a2', 'b2'): 2, ('b1', 'b2'): 2}
        one = sum(c for c, X in T if X and X != L)
        rep('1.3 l=%d f=%d: values on pairs of cells, and on the table with the value 1' % (l, f), pairs == expect and one == -1, '%s %d' % (pairs, one))

# a table that depends on the number of sites only: all pairs and all stars on N sites
def table(N):
    sites = range(N)
    t = [q * (N - q) for q in range(N + 1)]
    for q in range(N + 1):
        X = set(range(q))
        for c in sites:
            for k in range(2, N):
                for Y in itertools.combinations([v for v in sites if v != c], k):
                    w = len(X & set(Y)) + (k - 1 if c in X else 0)
                    t[q] += min(w, 2 * k - 1 - w)
    return t
F = {  # one representative of each of the eight classes of facets for five parties, arXiv:1505.07839 and arXiv:1903.09148
 'SA1': 'A+B-AB', 'MMI1': 'AB+AC+BC-A-B-C-ABC', 'MMI2': 'AB+ACD+BCD-A-B-CD-ABCD'}
def parse(s):
    out, sg, w = {}, 1, ''
    for ch in s + '+':
        if ch in '+-':
            if w: out[w] = out.get(w, 0) + sg
            sg, w = (1 if ch == '+' else -1), ''
        else: w += ch
    return out
import json, os
data = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'inequalities.json')))['facets']
rep('2.0 data file agrees with three forms written here', all(data[k] == parse(v) for k, v in F.items()) and len(data) == 8)
N, U = 7, table(7)
least, zero, count = None, 0, 0
for name, q in data.items():
    for sizes in itertools.product(range(N + 1), repeat=5):
        if sum(sizes) > N - 1: continue
        lab = dict(zip('ABCDE', sizes)); red = {}
        for X, c in q.items():
            Y = ''.join(ch for ch in X if lab[ch]); red[Y] = red.get(Y, 0) + c
        full = ''.join(ch for ch in 'ABCDE' if lab[ch]); red.pop('', None)
        if not any(red.values()): zero += 1; continue
        v = sum(c * U[sum(lab[ch] for ch in X)] for X, c in q.items()); count += 1
        least = v if least is None else min(least, v)
mon = data['MMI1']; ghz = sum(c for X, c in mon.items())           # the table with the value 1 violates one of the forms
rep('2.1 eight forms on all groupings of the table: at least 1; control -1', least >= 1 and ghz == -1, 'least %d, groupings %d, zero forms %d' % (least, count, zero))

def shortest(P, Q, length, idx):
    best = sorted((sum(length(P[i], Q[j]) for i, j in zip(idx, s)), s) for s in itertools.permutations(idx))
    return best[0][1], (best[1][0] - best[0][0] if len(best) > 1 else math.inf)
def pattern(idx, pair):
    s = {i: i for i in idx}
    if pair[0] in s and pair[1] in s: s[pair[0]], s[pair[1]] = pair[1], pair[0]
    return tuple(s[i] for i in idx)
def config(near):
    """five arcs in four clusters, the first two arcs form a pair; near: they nearly touch"""
    P, Q = [], []
    w = [.020, .001 if near else .060, .020]
    P += [0, w[0] + w[1]]; Q += [w[0], sum(w)]
    for k in (1, 2, 3):
        x = k * math.pi / 2 + random.uniform(-.2, .2); P.append(x); Q.append(x + random.uniform(.01, .08))
    return P, Q
for near in (True, False):
    good = []
    for _ in range(12):
        P, Q = config(near)
        for rho in (8., 12.):
            ch = lambda x, y: 2 * math.asinh(math.sinh(rho) * abs(math.sin((x - y) / 2)))
            good.append(all(shortest(P, Q, ch, I)[0] == pattern(I, (0, 1)) for r in range(1, 6) for I in itertools.combinations(range(5), r)))
    if near: a = all(good)
    else: rep('3.1 chords in two discs, 24 cases: the predicted matching is the shortest; control without the second condition', a and not all(good))
def light(near):
    P, Q = [], []
    for k in range(4):
        th, t, b = k * math.pi / 2 + random.uniform(-.2, .2), random.uniform(-.3, .3), math.exp(random.uniform(-1, 1))
        pt = lambda x: (th + t + b * x, th - t + x / b)
        w = [.02, .001 if near else .06, .02] if k == 0 else [random.uniform(.01, .05)]
        P.append(pt(0)); Q.append(pt(w[0]))
        if k == 0: P.append(pt(w[0] + w[1])); Q.append(pt(sum(w)))
    return P, Q
for near in (True, False):
    good = []
    for _ in range(24):
        P, Q = light(near)
        def ln(x, y):
            v = math.sin((x[0] - y[0]) / 2) * math.sin((x[1] - y[1]) / 2)
            assert v > 0
            return math.log(v)
        good.append(all(shortest(P, Q, ln, I)[0] == pattern(I, (0, 1)) for r in range(1, 6) for I in itertools.combinations(range(5), r)))
    if near: a = all(good)
    else: rep('3.2 points at different times, 24 cases: the same', a and not all(good))
print('RESULT ALL CHECKS PASSED' if not bad else 'RESULT %d FAILED' % bad)
sys.exit(bad > 0)
