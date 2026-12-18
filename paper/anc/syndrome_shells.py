"""Build Z parity certificates geometrically. Sets, no check matrix.
Run as python -I -B syndrome_shells.py; writes syndrome_shells.json in the working directory.
"""
from itertools import product, pairwise
from collections import Counter,defaultdict
from pathlib import Path
import json

X = [(0,3,6,12),(0,3,6,9),(0,3,6,9)]
Q = [[(3,12),(0,9),(0,3)],[(6,12),(6,9),(3,6)],[(9,12),(9,12),(3,12)]]
T = [(12,13),(9,10),(3,4)]
def grid(c):
    return [sorted({v for a in t for v in (a,a+1)}) for t in c]
def edit(p,i,a):
    q=list(p)
    q[i]=a
    return tuple(q)
def plane(p,n):
    return [(i,p) for i in range(3) if i!=n]+[
        (i,edit(p,3-n-i,p[3-n-i]+1)) for i in range(3) if i!=n]
def content(row):
    # Boundary in physical qubits of a face, rod or terminal check.
    t,p,n=row
    if t==0:
        return set(plane(p,n))
    if t==4:
        return {(k+3,p) for k in (1,2,3)}
    return {(t+3,p),(t+3,edit(p,n,p[n]+1))} | ({(n,p)} if t<=2 else set())

seen=set()
bits=set()
rels=[]
def relation(r):
    boundary=set()
    for check in r:
        qs=content(check)
        boundary.symmetric_difference_update(qs)
        bits.update(qs)
    assert not boundary
    seen.update(r)
    rels.append(r)
def panel(lo,hi,n,l):
    ranges=[range(x,y) for x,y in zip(lo,hi)]
    ranges[n]=[l]
    return {(0,p,n) for p in product(*ranges)}

# Sum the tiles of each of the six sides of a coarse x cuboid.
for intervals in product(*(pairwise(t) for t in grid(X))):
    lo,hi=zip(*intervals)
    relation(set.union(*(panel(lo,hi,n,v) for n in range(3) for v in intervals[n])))
# For each q rectangle sum its unit rod checks. The incident layers
# have an x-boundary, cancelled by its tiled x sheet.
for k,c in enumerate(Q,start=1):
    g=grid(c)
    for n in range(3):
        lines=[list(pairwise(t)) for t in g]
        lines[n]=[(v,v) for v in g[n]]
        for spans in product(*lines):
            lo,hi=zip(*spans)
            r=set()
            for i in range(3):
                if i==n:
                    continue
                h=3-n-i
                for side in spans[h]:
                    for u in range(*spans[i]):
                        r.add((k,edit(edit(lo,h,side),i,u),i))
            if k<3:
                r.update(panel(lo,hi,n,lo[n]))
            relation(r)
# Two terminal rows and a copy of the joining segment on each rod layer.
for p in product(*T):
    for i in range(3):
        if p[i]==T[i][0]:
            q=edit(p,i,p[i]+1)
            relation({(4,p,0),(4,q,0)}|{(k,p,i) for k in (1,2,3)})

def independent_count(family):
    pool={}
    for rel in family:
        s=set(rel)
        while s:
            a=min(s)
            if a in pool:
                s.symmetric_difference_update(pool[a])
            else:
                pool[a]=s
                break
    return len(pool)
def dimension(r):
    return len(r)-independent_count(z & r for z in rels)
pts=defaultdict(set)
for r in seen:
    pts[r[1]].add(r)
ps=[[*p,len(rs),dimension(rs)] for p,rs in sorted(pts.items())]
boxes=[]
for p in product(range(5),repeat=3):
    rs=set.union(*(pts[q] for q in product(*[(3*u-1,3*u) for u in p])))
    if rs:
        boxes.append([*p,len(rs),dimension(rs)])
nr=independent_count(rels)
# All checks in 'seen' have a relation containing them. Compare the
# cardinality and relation rank to independent matrix enumeration.
result=dict(z=len(seen),qubits=len(bits),rank=len(seen)-nr,relations=nr,
            units=sum(all(r not in w for w in rels) for r in seen),points=ps,boxes=boxes)
for key in ('points','boxes'):
    print(key,len(result[key]),sorted(Counter(row[-1] for row in result[key]).items()))
print({k:v for k,v in result.items() if isinstance(v,int)})
Path("syndrome_shells.json").write_text(json.dumps(result,sort_keys=True)+"\n",encoding="ascii")
