"""Finite identity checks, engine I. Python standard library only."""
from collections import Counter
from functools import lru_cache
from pathlib import Path
from cmath import exp
from math import tanh
import hashlib
import json


def digest(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True).encode()).hexdigest()


# Eight places on a periodic line. Edge i is a ZZ check on i,i+1.
# Atoms 8 and 9 are extra copies of the singleton qubit declarations at 1 and 6.
def submasks(mask):
    initial = mask
    while mask:
        yield mask
        mask = (mask - 1) & initial


def rank(words):
    basis = {}
    for w in words:
        while w:
            if w.bit_length() in basis:
                w ^= basis[w.bit_length()]
            else:
                basis[w.bit_length()] = w
                break
    return len(basis)


@lru_cache(None)
def fragment(mask, side=None):
    rows = [(1 << i) | (1 << ((i+1) % 8)) for i in range(8) if mask >> i & 1]
    vertices = (mask >> 8 & 1)*2 + (mask >> 9 & 1)*64
    for w in rows:
        vertices |= w
    letters = [((vertices >> i) & 1) + 2*((mask >> ((i-1) % 8)) & 1)
               + 4*((mask >> i) & 1) for i in range(8)]
    count = Counter()
    for i in range(8):
        key = (i % 2, letters[i-1], letters[i], letters[(i+1) % 8])
        if any(key[1:]) and side in (None, i//4):
            count[key] += 1
    return count, vertices.bit_count() - rank(rows)


def gadget(same):
    # Paths translated by 32. Distinct isolated neighbourhoods.
    rows = [3 << (i+base) for base in (0,32) for i in range(15)]
    pins = [0, 15 if same else 47]
    rows += [1 << i for i in pins]
    a = [int(i % 32 < 16)+2*int(i in pins)+4*int(i % 32 < 15) for i in range(64)]
    hist = sorted((i % 2, a[i-1], a[i], a[(i+1) % 64]) for i in range(64))
    return hist, 32-rank(rows)


def padding():
    anchors = list(range(8)) + [1,6]
    windows = [sum(1 << j for j, x in enumerate(anchors) if (x-i) % 8 < 4)
               for i in range(8)]
    local = sorted(set().union(*(set(submasks(w)) for w in windows)))
    terms = [(s, [(t, (-1)**(s.bit_count()-t.bit_count())) for t in submasks(s)])
             for s in local]
    checks = []
    flux = []
    for a in range(1024):
        c = Counter()
        net = [fragment(a,0)[0].copy(), fragment(a,1)[0].copy()]
        for u, differences in terms:
            if u & a == u:
                owner = min(x for j,x in enumerate(anchors) if u >> j & 1)//4
                for t, sign in differences:
                    c[t] += sign
                    for key,m in fragment(t)[0].items():
                        net[owner][key] -= m*sign
        assert all(net[0][word] == -net[1][word] for word in set(net[0])|set(net[1]))
        flux.append(sorted((w,f) for w,f in net[0].items() if f))
        h = fragment(a)[0].copy()
        k = 0
        for t in local:
            copies = 256-c[t]
            assert 0 <= copies <= 512
            freq, bits = fragment(t)
            for word, number in freq.items():
                h[word] += number*copies
            k += bits*copies
        if not a:
            baseline = h.copy()
        assert h == baseline
        checks.append([k] + [c[t] for t in local])
    p0, k0 = gadget(False)
    p1, k1 = gadget(True)
    assert p0 == p1 and (k0,k1) == (0,1)
    cap = 512*sum(fragment(t)[1] for t in local)
    assert all(row[0]+(cap-row[0])*k1+row[0]*k0 == cap for row in checks)
    return dict(cases=len(checks), local_subsets=len(local), nonblank_words=len(baseline),
                hist=digest(sorted(baseline.items())), table=digest(checks),
                pins=digest(p0), rank_range=[min(r[0] for r in checks),max(r[0] for r in checks)],
                flux=digest(flux), transfers=sum(bool(z) for z in flux),
                cap=cap)


def zero(n):
    return [[0j]*n for _ in range(n)]


def diag(v):
    return [[x if i == j else 0j for j in range(len(v))] for i,x in enumerate(v)]


def add(*matrices):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*matrices)]


def scale(a,k):
    return [[x*k for x in row] for row in a]


def mul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def dagger(a):
    return [[z.conjugate() for z in row] for row in zip(*a)]


def matrix_exp(a):
    term = total = diag([1]*len(a))
    for k in range(1,45):
        term = scale(mul(term,a),1/k)
        total = add(total,term)
    return total


def norm(a):
    return max(sum(map(abs,r)) for r in a)


def vector(a):
    return [[round(x.real*10**10),round(x.imag*10**10)] for row in a for x in row]


def gas():
    # Two disjoint transverse fields and a bridging Y tensor X.
    energy = [.5,-.1,.1,-.5]
    h = diag(energy)
    e = diag([exp(y/2) for y in energy])
    v = [zero(4) for _ in range(3)]
    for j in range(4):
        v[0][j ^ 2][j] = .02
        v[1][j ^ 1][j] = .03
        v[2][j ^ 3][j] = .012j*(1 if j < 2 else -1)
    parts = {}
    for s in range(8):
        a = add(h,*(v[i] for i in range(3) if s >> i & 1))
        k = mul(mul(e,matrix_exp(scale(a,-1))),e)
        parts[s] = add(k,*(scale(parts[t],-1) for t in range(s) if t & s == t))
        assert norm(add(parts[s],scale(dagger(parts[s]),-1))) < 1e-13
    assert norm(add(parts[3],scale(mul(parts[1],parts[2]),-1))) < 1e-13
    connected = [1,2,4,5,6,7]
    lam = .15
    eye = diag([1]*4)
    q = {}
    for s in connected:
        assert norm(parts[s]) < lam**s.bit_count()
        q[s] = add(parts[s],scale(eye,lam**s.bit_count()))
    # Enumerate the negative partition anew for each fixed positive family.
    families = [(),(1,2)]+[(s,) for s in connected]
    ans = zero(4)
    weights = []
    for positives in families:
        w = 0
        for negatives in families:
            if all({a,b} == {1,2} for a in positives for b in negatives):
                w += (-1)**len(negatives)*lam**sum(t.bit_count() for t in negatives)
        assert w > 0
        z = eye
        for j in positives:
            z = mul(z,q[j])
        ans = add(ans,scale(z,w))
        weights.append(round(w*10**10))
    assert norm(add(ans,scale(k,-1))) < 1e-12
    return dict(positive_weights=weights, kernel=vector(ans),
                pieces=digest([vector(parts[j]) for j in range(8)]))


def bath():
    levels = [0,.4,1.9]
    beta = 1.3
    sig = diag([exp(-beta*x) for x in levels])
    a = [[1,.7j,1],[ -.7j,-1,.3],[1,.3,0]]
    samples = []
    for z in (-1,-.4,0,.25,1):
        w = [[x-y for y in levels] for x in levels]
        j = [[a[r][s]*exp(-.7*x*x-beta*x/4+1j*z*x) for s,x in enumerate(row)]
             for r,row in enumerate(w)]
        m = mul(dagger(j),j)
        b = [[.5j*tanh(beta*x/4)*m[r][s] for s,x in enumerate(row)]
             for r,row in enumerate(w)]
        loss = scale(add(mul(m,sig),mul(sig,m)),-.5)
        dissip = add(mul(mul(j,sig),dagger(j)),loss)
        change = add(dissip,scale(mul(b,sig),-1j),scale(mul(sig,b),1j))
        assert norm(change) < 1e-13 and norm(dissip) > .001
        samples.append(vector(dissip))
    return digest(samples)


if __name__ == "__main__":
    result = dict(padding=padding(),gas=gas(),bath=bath())
    Path(__file__).with_suffix(".run.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n", encoding="utf-8")
