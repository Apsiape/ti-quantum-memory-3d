"""Test Z punctures by binary reduction of the physical check matrix.
Independent of the geometric syzygy enumeration in syndrome_shells.py.
Run as python -I -B syndrome_elim.py; writes syndrome_elim.json in the working directory.
"""
from itertools import product
from collections import defaultdict, Counter
from pathlib import Path
import json

corners = [(0,3,9),(3,0,0),(6,6,6),(9,12,12),(12,9,3)]
owners = [(0,1,2,4),(1,4),(2,4),(3,4),(4,)]
pins = [[set(corners[k][i]+d for k in seq for d in (0,1))
         for i in range(3)] for seq in owners]
def has(cell,p,dirs=()):
    axes=pins[cell]
    return (all(min(t)<=p[i] and p[i]+int(i in dirs)<=max(t)
                for i,t in enumerate(axes))
            and sum(i not in dirs and p[i] in t for i,t in enumerate(axes))
            >= (1,2,2,2,3)[cell])
def inc(p,i):
    return tuple(x+int(i==j) for j,x in enumerate(p))

basis={}
bit={}
deps=[]
grp=defaultdict(int)
points=defaultdict(int)
anchors=[]
def append(p,qubits):
    row=0
    for v in qubits:
        row ^= 1<<bit.setdefault(v,len(bit))
    r=1<<len(anchors)
    anchors.append(p)
    if all(v%3!=1 for v in p):
        grp[tuple((v+1)//3 for v in p)] |= r
    points[p] |= r
    while row:
        pivot=row.bit_length()
        if pivot not in basis:
            basis[pivot]=(row,r)
            return
        w,d=basis[pivot]
        row^=w
        r^=d
    deps.append(r)
for p in product(range(14),repeat=3):
    for i in range(3):
        j=(i+1)%3
        if has(0,p,(i,j)):
            append(p,[("u",i,p),("u",j,p),("u",i,inc(p,j)),("u",j,inc(p,i))])
        for k in (1,2,3):
            if has(k,p,(i,)):
                append(p,[("v",k,p),("v",k,inc(p,i))]+([("u",i,p)] if k<3 else []))
    if has(4,p):
        append(p,[("v",k,p) for k in (1,2,3)])

def attainable_dimension(mask):
    # Impose all dependencies on the syndrome with zeros outside this mask.
    piv={}
    for d in deps:
        z=d & mask
        while z:
            j=z & -z
            if j not in piv:
                piv[j]=z
                break
            z^=piv[j]
    return mask.bit_count()-len(piv)
def summarize(groups):
    return [[*p,mask.bit_count(),attainable_dimension(mask)]
            for p,mask in sorted(groups.items())]
covered=0
for z in deps:
    covered|=z
result=dict(z=len(anchors),qubits=len(bit),rank=len(basis),relations=len(deps),
            units=len(anchors)-covered.bit_count(),points=summarize(points),boxes=summarize(grp))
for key in ('points','boxes'):
    print(key,len(result[key]),sorted(Counter(row[-1] for row in result[key]).items()))
print({k:v for k,v in result.items() if isinstance(v,int)})
Path("syndrome_elim.json").write_text(json.dumps(result,sort_keys=True)+"\n",encoding="ascii")
