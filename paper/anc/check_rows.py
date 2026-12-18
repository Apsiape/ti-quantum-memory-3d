"""Engine 1. Build the subdivided carrier matrices by raster tests."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
import json

# Private terminal corners for x, q1, q2, q3, z. Arbitrary separated
# intervals in each axis test the algebra without the enormous padding.
corners = [(0,3,9),(3,0,0),(6,6,6),(9,12,12),(12,9,3)]
up = [(0,1,2,4),(1,4),(2,4),(3,4),(4,)]
axis = [[{corners[t][i]+r for t in above for r in range(2)}
          for i in range(3)] for above in up]

def shift(p,i):
    return tuple(v+(k==i) for k,v in enumerate(p))

def cells(c,d):
    for dirs in combinations(range(3),d):
        for p in product(*[range(min(a),max(a)+1-(i in dirs))
                           for i,a in enumerate(axis[c])]):
            if sum(p[i] in a for i,a in enumerate(axis[c]) if i not in dirs)>=cmin[c]:
                yield (p,dirs)

cmin = [1,2,2,2,3]
vs = [{p for p,_ in cells(c,0)} for c in range(5)]
es = [{(p,a[0]) for p,a in cells(c,1)} for c in range(4)]
fs = set(cells(0,2))
qe = {e:n for n,e in enumerate(sorted(es[0]))}
qv = {(c,p):n for n,(c,p) in enumerate(sorted((c,p) for c in (1,2,3)
           for p in vs[c]),start=len(qe))}
n = len(qe)+len(qv)
xs = {v:0 for v in vs[0]}
for (p,i),idx in qe.items():
    xs[p] ^= 1<<idx
    xs[shift(p,i)] ^= 1<<idx
for (c,p),idx in qv.items():
    if c!=3:
        xs[p] ^= 1<<idx
zs=[]
for p,(i,j) in sorted(fs):
    zs.append(sum(1<<qe[e] for e in [(p,i),(p,j),(shift(p,j),i),(shift(p,i),j)]))
for c in (1,2,3):
    for p,i in sorted(es[c]):
        row=(1<<qv[c,p])^(1<<qv[c,shift(p,i)])
        zs.append(row ^ ((1<<qe[p,i]) if c!=3 else 0))
for p in sorted(vs[4]):
    zs.append(sum(1<<qv[c,p] for c in (1,2,3)))

def rank(rows):
    piv={}
    for x in rows:
        while x:
            k=x.bit_length()
            if k not in piv:
                piv[k]=x
                break
            x^=piv[k]
    return len(piv)

def transpose(rows):
    t=[0]*n
    for j,x in enumerate(rows):
        while x:
            bit=x&-x
            t[bit.bit_length()-1]|=1<<j
            x-=bit
    return t

xrows=list(xs.values())
xt=transpose(xrows)
zt=transpose(zs)
for z in zs:
    mask=0
    while z:
        bit=z&-z
        mask^=xt[bit.bit_length()-1]
        z-=bit
    assert mask==0

def hist(rows):
    return dict(sorted(Counter(x.bit_count() for x in rows).items()))

# Count one-check Z syndromes using pivots of the column image.
basis={}
for x in zt:
    while x:
        k=x.bit_length()
        if k not in basis:
            basis[k]=x
            break
        x^=basis[k]
unit=0
for j in range(len(zs)):
    x=1<<j
    while x and x.bit_length() in basis:
        x^=basis[x.bit_length()]
    unit+=not x

assert n-rank(xrows)-rank(zs)==1
code=dict(n=n,rx=rank(xrows),rz=rank(zs),free=1,
          wx=hist(xrows),wz=hist(zs),dx=hist(xt),dz=hist(zt),unit=unit)

# Exact insertion gas with exclusions and three support terms, by direct sum.
gas=Q()
marg=[Q() for _ in range(10)]
for mask in range(1024):
    if mask&(mask<<1):
        continue
    w=Q(1)
    for i in range(10):
        if mask>>i&1:
            w*=Q(i+2,500)
    for t in [0b100100001,0b1010010100,0b1111000]:
        w*=1+Q(((mask&t).bit_count())**2,37)
    gas+=w
    for i in range(10):
        if mask>>i&1:
            marg[i]+=w

# A combinatorial test of gap shrink, with toy 2D grid and synthetic points.
# Count parent-component statistics for every subset of a small position list.
pts=[(0,0),(4,0),(9,1),(15,1),(16,3),(26,6),(41,0),(9,8),(12,17),(33,16)]
def components(points,d):
    points=set(points)
    out=[]
    while points:
        nodes=[points.pop()]
        for x,y in nodes:
            near={q for q in points if max(abs(q[0]-x),abs(q[1]-y))<=d}
            nodes.extend(near)
            points.difference_update(near)
        out.append(nodes)
    return out
summ=Counter()
for mask in range(1024):
    active=[p for i,p in enumerate(pts) if mask>>i&1]
    clusters=components(active,8)
    left=[p for g in clusters if len(g)>1 for p in g]
    covered={(x,y) for x in range(-2,13) for y in range(-2,7)
             if any(max(abs(x-a//4),abs(y-b//4))<=1 for a,b in left)}
    groups=components(covered,2)
    assert 2*len(groups)<=len(left)
    summ[len(left),len(covered),len(groups)]+=1

result=dict(code=code,gas=str(gas),occupancy=[str(x/gas) for x in marg],
            gaps=[[*k,v] for k,v in sorted(summ.items())])
# Variable periods. Expand words explicitly and try every possible count
# of extended intervals for each residue at the beginning of a size band.
bands=[]
for base in (2,4,8):
    for k in range(1,4):
        sam=[]
        for letter in ("a","d"):
            w=letter
            for _ in range(k):
                w="".join("a"*base+("d" if t=="d" else "") for t in w)
            sam.append(len(w))
        p,q=sam
        cases=[]
        for L in range(p**3,p**3+p):
            good=[]
            for n1 in range(p):
                n0,r=divmod(L-q*n1,p)
                if r==0 and n0>=0:
                    good.append((n0,n1))
            assert len(good)==1
            cases.append(good[0])
        bands.append([base,k,p,q,sum(a*a+d*d for a,d in cases),min(a for a,d in cases)])
# Marker weights use coefficients in 1,g,g^2,g^3, g^4=2.
steps=[]
for t in range(4):
    marks=[t]
    traj=[]
    for depth in range(25):
        traj.append([marks.count(r) for r in range(4)])
        marks=[q for j in marks for q in ([j+1] if j<3 else [0,0])]
    steps.append(traj)
# Two-sided forcing. Diagonalized Green solution for a toy transfer
# [[2,1],[1,2]] on a finite horizon, with initial stable and final
# unstable components zero; forcing (i+1,(-1)^i/(i+1)).
def g(i):
    return Q(i+1), Q((-1)**i,i+1)
def solution(j):
    s=sum(((g(i)[0]-g(i)[1])/2 for i in range(j)),Q())
    u=-sum(((g(i)[0]+g(i)[1])/2*Q(3)**(j-1-i) for i in range(j,12)),Q())
    return [str(s+u),str(u-s)]
result.update(bands=bands,markers=steps,trajectory=[solution(j) for j in range(13)])
# Pull back the parent Z1 Z2 via 48 clean tree paths. Compare only
# modulo rows of the smaller mesh; leave the other syndromes unrestricted.
from itertools import permutations
allowed=[{x[i]+r for x in corners[1:3] for r in (0,1)} for i in range(3)]
sub=[]
j=0
for p,dirs in sorted(fs):
    t=3-sum(dirs)
    if p[t] in allowed[t]:
        sub.append(zs[j])
    j+=1
for c in (1,2,3):
    for p,i in sorted(es[c]):
        if c<3 and all(p[t]-corners[c][t] in range(2-int(t==i)) for t in range(3)):
            sub.append(zs[j])
        j+=1
obs=[]
for r in product(range(2),repeat=3):
    p0,p1=[tuple(v+d for v,d in zip(vs0,r)) for vs0 in corners[1:3]]
    for seq in permutations(range(3)):
        p=p0
        word=(1<<qv[1,p])^(1<<qv[2,p1])
        for i in seq:
            while p[i]<p1[i]:
                word^=1<<qe[p,i]
                p=shift(p,i)
        assert p==p1 and all((word&x).bit_count()%2==0 for x in xrows)
        obs.append(word)
assert rank(zs+[obs[0]])==rank(zs)+1
assert rank(sub+[x^obs[0] for x in obs])==rank(sub)
result.update(mesh_cases=len(obs),relative_weights=hist([x^obs[0] for x in obs]))
Path("check_rows.run.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n",encoding="utf-8")

