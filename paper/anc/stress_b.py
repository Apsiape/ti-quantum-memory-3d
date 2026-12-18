"""Independent calculation by observation classes, circular runs and suffix telescoping."""
from collections import defaultdict
import hashlib
import itertools
import json
from pathlib import Path

def probe():
    # Group by observed labels and ask if motion distinguishes any two positions.
    full = defaultdict(set)
    coarse = defaultdict(set)
    for j in range(64):
        for i in range(1967):
            p = i*64+j
            ans = tuple(-1 if y<0 else 1 if y>=125888 else 0 for y in range(p-4,p+5))
            full[(int(i<1),int(i>1965),j)].add(ans)
            coarse[j].add(ans)
    assert all(len(x)==1 for x in full.values())
    entries = sorted((k,next(iter(x))) for k,x in full.items())
    return [len(entries),len([1 for x in coarse.values() if len(x)!=1]),
            hashlib.sha256(str(entries).encode()).hexdigest()]

def residual(code, step, distance):
    # Cut at each circular spacing exceeding step. A run bounded on
    # both sides by larger than distance is isolated. Keep large runs.
    v = [i for i in range(10) if code & (2**i)]
    l = len(v)
    if l==0:
        return 0
    g = [v[i]-v[i-1]+10*(i==0) for i in range(l)]
    cuts = [i for i in range(l) if g[i]>step]
    if len(cuts)<2:
        return 0 if l<=3 else code
    for a,b in zip(cuts,cuts[1:]+cuts[:1]):
        if min(g[a],g[b])>distance and (b-a)%l<=3:
            code -= sum(2**x for x in (v+v)[a:(b if b>a else b+l)])
    return code
def circle():
    table = [(residual(m,1,4),residual(m,3,2)) for m in range(1024)]
    r=[0,0,0]
    for color in itertools.product(range(3),repeat=10):
        top = sum(2**i for i,t in enumerate(color) if t!=0)
        small = sum(2**i for i,t in enumerate(color) if t==2)
        r[0]+=1
        for j in [0,1]:
            r[1+j] += int((table[small][j]|table[top][0])!=table[top][0])
    return r

pts = ((-1,-1,-1),(0,0,-1),(-1,0,0),(0,-1,0),(1,0,0),(3,0,0),(5,0,0))
owners = (pts[2],pts[1],pts[3],(0,0,0),(2,0,0),(4,0,0),pts[1],pts[2])
edges = ({0,1,2,3},{0,1},{2,3},{0,1},{4,5},{5,6},{1},{2})
def side(p):
    return int(p[0]>=0) + 2*int(p[1]>=0) + 4*int(p[2]>=0)
def tabulate(s):
    ids = {i for i in range(8) if 2**i&s}
    q = set().union(*(edges[i] for i in ids))
    checks = ids - {6,7}
    tile = {}
    for point in {pts[j] for j in q}|{owners[i] for i in checks}:
        label = sum(2**i for i in checks if owners[i]==point)
        for j in q:
            if pts[j]==point:
                label += 2**(6+j)+sum(2**(13+i) for i in checks if j in edges[i])
        tile[point]=label
    # Count orbits of all Z-valid strings under explicit X flips.
    valid = set()
    for bits in itertools.product((0,1),repeat=len(q)):
        b = frozenset(j for j,t in zip(sorted(q),bits) if t)
        if all(len(b&edges[i])%2==0 for i in checks-{0,3}):
            valid.add(b)
    orbits=set()
    for b in valid:
        orb={b}
        for x in checks & {0,3}:
            orb.update([t^edges[x] for t in orb])
        assert orb<=valid
        orbits.add(frozenset(orb))
    k = len(orbits).bit_length()-1
    assert len(orbits)==2**k
    h={}
    offsets = list(itertools.product((-1,0,1), repeat=3))
    for x,y,z in itertools.product(range(-2,7),range(-2,2),range(-2,2)):
        w = tuple((i,tile[x+a,y+b,z+c]) for i,(a,b,c) in enumerate(offsets) if (x+a,y+b,z+c) in tile)
        if w:
            h[((x%16,y%16,z%16),w)] = side((x,y,z))
    return k,h
def audit():
    d = [tabulate(s) for s in range(256)]
    # All diameter-four sets lie in one of two slabs, x >= 0 or x <= 3.
    right, left = 126, 223
    masks = [m for m in range(1,256) if (m&right)==m or (m&left)==m]
    words = set().union(*(set(d[m][1]) for m in masks))
    gross = 256*sum(d[m][0] for m in masks)
    report=hashlib.sha256()
    flux=0
    for s,(k,h) in enumerate(d):
        c=defaultdict(int)
        for m,v in ((s&right,1),(s&left,1),(s&left&right,-1)):
            c[m]+=v
        for w in set(h).union(*(d[m][1] for m in c)):
            assert int(w in h)==sum(v*int(w in d[m][1]) for m,v in c.items())
        kadd=gross-sum(v*d[m][0] for m,v in c.items())
        delta=defaultdict(int)
        for w,o in h.items():
            delta[o,w]+=1
        suffix=s
        for j in sorted(range(8),key=owners.__getitem__):
            if (2**j)&s:
                region=side(owners[j])
                for w in d[suffix][1]:
                    delta[region,w]-=1
                suffix-=2**j
                for w in d[suffix][1]:
                    delta[region,w]+=1
        values=sorted((r,w,v) for (r,w),v in delta.items() if v!=0)
        flux += int(len(values)>0)
        report.update(str((s,k,kadd,values)).encode())
    return [len(masks),len(words),flux,report.hexdigest()]
if __name__=='__main__':
    result={'mixed':audit(),'flags':probe(),'repair':circle()}
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n')

