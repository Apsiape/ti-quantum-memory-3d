"""Additional finite tests. First method. No input files."""
from collections import Counter
from itertools import product
from hashlib import sha256
from pathlib import Path
import json

def flag_test():
    # Predict relative box for any site within four fine steps, using just
    # flags on the raw site and the t-offset. Negative control drops flags.
    t = 64
    data = {}
    blind = {}
    for x in range(1967*t):
        raw, j = divmod(x,t)
        key = (int(raw==0),int(raw==1966),j)
        ans = tuple(int(raw==1966 and j+dx>=t)-int(raw==0 and j+dx<0)
                    for dx in range(-4,5))
        assert ans == tuple((x+dx)//(1967*t) for dx in range(-4,5))
        data[key] = ans
        blind.setdefault(j,set()).add(ans)
    return [len(data), sum(len(v)>1 for v in blind.values()),
            sha256(repr(sorted(data.items())).encode()).hexdigest()]

def after(bits,link,iso):
    # Circle of ten sites, cap 3. Work with sets and flood-fill each component.
    d = lambda x,y: min((x-y)%10,(y-x)%10)
    rem = set(bits)
    keep = set()
    while rem:
        comp = {rem.pop()}
        while True:
            more = {x for x in rem if any(d(x,y)<=link for y in comp)}
            if not more:
                break
            comp.update(more)
            rem.difference_update(more)
        if len(comp)>3 or any(d(x,y)<=iso for x in comp for y in bits-comp):
            keep.update(comp)
    return keep

def repair():
    aux = {}
    bare = {}
    for i in range(1024):
        sites = {j for j in range(10) if i>>j&1}
        aux[i] = after(sites,1,4)
        bare[i] = after(sites,3,2)
    n = naive = bad = 0
    for m in range(1024):
        s = m
        while True:
            n += 1
            naive += bool(aux[s]-aux[m])
            bad += bool(bare[s]-aux[m])
            if s == 0:
                break
            s = (s-1)&m
    assert naive and not bad
    return n, naive, bad

qpos = [(-1,-1,-1),(0,0,-1),(-1,0,0),(0,-1,0),(1,0,0),(3,0,0),(5,0,0)]
at = [(-1,0,0),(0,0,-1),(0,-1,0),(0,0,0),(2,0,0),(4,0,0),qpos[1],qpos[2]]
rows = [15,3,12,3,48,96,2,4] # atoms 0,3 are X; 1,2,4,5 Z; 6,7 qubit-only
def rank(v):
    piv = {}
    for x in v:
        while x and x.bit_length() in piv:
            x ^= piv[x.bit_length()]
        if x:
            piv[x.bit_length()] = x
    return len(piv)
def octant(p):
    return sum(int(x>=0)<<i for i,x in enumerate(p))
def fragment(m):
    cells = Counter()
    qubits = 0
    ids = [i for i in range(8) if m>>i&1]
    for i in ids:
        row = rows[i]
        qubits |= row
        if i<6:
            cells[at[i]] |= 1<<i
        for j,pos in enumerate(qpos):
            if row>>j&1:
                cells[pos] |= 1<<(j+6)
                if i<6:
                    cells[pos] |= 1<<(i+13)
    xx = [rows[i] for i in ids if i in (0,3)]
    zz = [rows[i] for i in ids if i in (1,2,4,5)]
    assert not any((x&z).bit_count()%2 for x in xx for z in zz)
    dim = qubits.bit_count()-rank(xx)-rank(zz)
    words = {}
    for (x,y,z),letter in cells.items():
        for a,b,c in product(range(-1,2), repeat=3):
            centre = x-a,y-b,z-c
            words.setdefault(centre,[]).append((9*a+3*b+c+13,letter))
    parts = [Counter() for _ in range(8)]
    for p,w in words.items():
        key = (tuple(i%16 for i in p),tuple(sorted(w)))
        parts[octant(p)][key] += 1
    return dim, parts, sum(parts,Counter())
def nonempty(m):
    s=m
    while s:
        yield s
        s=(s-1)&m
def mixed():
    # The local observation radius is one and the atom radius is one.
    # Diameter four suffices. Coordinates use a common lift at the origin.
    fr = [fragment(m) for m in range(256)]
    local = {}
    for s in range(1,256):
        a=[at[i] for i in range(8) if s>>i&1]
        if max(max(x)-min(x) for x in zip(*a))<=4:
            local[s] = octant(min(a))
    digest = sha256()
    nonzero = []
    for m in range(256):
        coef = Counter()
        net = [p.copy() for p in fr[m][1]]
        for u in nonempty(m):
            if u not in local:
                continue
            o = local[u]
            for t in nonempty(u):
                sign = (-1)**((u^t).bit_count())
                coef[o,t] += sign
        corrected = fr[m][2].copy()
        k = 0
        for t in local:
            c = 0
            for o in range(8):
                v = coef[o,t]
                if v:
                    c += v
                    for w,f in fr[t][2].items():
                        net[o][w] -= v*f
            copies = 256-c
            assert copies>=0
            k += copies*fr[t][0]
            for w,f in fr[t][2].items():
                corrected[w] += copies*f
        if not m:
            baseline = corrected
        assert corrected==baseline
        totals = Counter()
        for part in net:
            totals.update(part)
        assert not any(totals.values())
        out = sorted((o,w,n) for o,ns in enumerate(net) for w,n in ns.items() if n)
        nonzero.append(bool(out))
        digest.update(repr((m,fr[m][0],k,out)).encode())
    return len(local),len(baseline),sum(nonzero),digest.hexdigest()
if __name__=='__main__':
    r = dict(flags=flag_test(),repair=repair(),mixed=mixed())
    Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2,sort_keys=True)+'\n')

