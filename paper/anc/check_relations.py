"""Independent engine. Closed lengths, incidence formulas, equality classes
and inverse-first enumeration. No imports from the forward implementation.
"""
from itertools import product,combinations
from hashlib import sha256
from math import prod
import json
results={}
d=sha256()
def emit(x):
    d.update((repr(x)+"\n").encode("ascii"))
def finish(key,n):
    global d
    results[key]=[n,d.hexdigest()]
    d=sha256()

total=0
for n in range(1,6):
    b=2**n
    emit((0,)*b)
    total+=b
    for i in range(8*n):
        prefix=1+9*i
        multiplicities=[2**(j*i//8) for j in range(9)]
        for r in range(8):
            a=multiplicities[r+1]//multiplicities[r]
            emit((prefix+(r+1)%8,)*a+(0,)*(b+1-a))
            total+=b+1
        emit((prefix,)*b)
        total+=b
    for h in range(1,18):
        B=b**h
        values=[B]
        for i in range(8*n):
            def excess(r,k):
                return sum(2**(n*(k-1-u)+(r+u)*i//8-r*i//8) for u in range(k))
            values.extend(B+excess(r,h) for r in range(8))
            values.append(B+b*excess(0,h-1))
        emit(tuple(values))
finish("intervals",total)
for a,b in product((16,17,32,33),repeat=2):
    def segment(k):
        return tuple(range(16))*(k//16)+(16,)*(k%16)
    emit(segment(a)+segment(b))
for j in range(5):
    v=[-1]*27
    if j==4: v[0]=v[9]=0
    elif j: v[0]=j
    emit(tuple(v))
finish("resets_and_marks",21)

# A terminal 3-cube is determined by nine axial entries. For each test
# corruption, a transverse line or a plane has two inconsistent reports.
coords=list(product(range(3),repeat=3))
for bits in product((0,1),repeat=9):
    site={v:tuple(bits[3*i+x] for i,x in enumerate(v)) for v in coords}
    for i in range(3):
        assert all(len({site[v][i] for v in coords if v[i]==j})==1 for j in range(3))
    emit((2*site[1,1,1][0],0,0))
for width in (4,3):
    for u in coords:
        for j in range(width):
            a=j%3
            emit(all(int(v==u)==int(w==u) for v in coords for w in coords if v[a]==w[a]))
finish("blocks",701)

# Opcode 10. The homogeneous lists give the centre mode. Each of the
# 26 single substitutions gives zero, independently of its position.
for active in (False,True):
    emit(2 if active else 1)
    for i in range(26): emit(0)
# A lone active entry in a terminal list matters through distance 12.
for distance in (12,13): emit(distance>12)
# The local equation at (53,54,1801) therefore requires the zero word.
for proposed in ("zero","terminal"): emit(proposed=="zero")
finish("headers",58)

# Reconstruct the straight-line listing from the grammar by address arithmetic.
# 16 primitives, indexed from one. Each gate has the next unoccupied address.
ops=[]
def node(op,l=0,r=0):
    ops.append((op,l,r))
    return 107+len(ops)
def combine(xs):
    idx=108
    for x in xs: idx=node(6,idx,x)
    return idx
faces=[[] for i in range(3)]
node(1)
for i in range(16): node(2,108+i)
status=109
cat=0
for s in range(27):
    p=4*s
    status=node(4,status,node(8,p))
    if s: cat=node(7,cat,p)
    a=node(12,p)
    for t in range(1,17):
        active=node(3,a,108+t)
        goal=node(t,p+1,p+2)
        valid=node(3,goal,p+3)
        status=node(4,status,node(5,active,valid))
    args=[node(3,p+i,108) for i in (1,2,3)]
    args.extend(node(3,p+i+1,p+(i+1)%3+1) for i in range(3))
    args.extend((node(3,p+1,109),node(3,p+1,node(11,p))))
    status=node(4,status,node(13,p,combine(args)))
    for i,stride in enumerate((9,3,1)):
        if s//stride%3==2: continue
        q=p+stride*4
        faces[i].extend((q+h,p+h) for h in range(4))
        j,k=[(2,3),(3,1),(1,2)][i]
        e=combine((node(3,p+j,q+j),node(3,p+k,q+k),node(3,p+j,q+k)))
        status=node(4,status,node(14+i,node(7,p,q),e))
status=node(4,status,node(9,cat))
out=node(10,cat)
for z,(tag,i,j) in enumerate(ops,108):
    assert max(i,j)<z
    emit((z,i,j,tag))
for f in faces: emit(sorted(f))
finish("net",len(ops))

# A conjunction of required equalities is a bit mask on the truth inputs.
size=out+1
for v in product((0,1,2,status,out,size,size+1,size+2),repeat=3):
    req=sum(128>>i for i in range(3) if v[i]>=size)
    req+=sum(16>>i for i in range(3) if v[i]==v[(i+1)%3])
    req+=2*(v[0]==status)+(v[0]==out)
    emit(bytes((x&req)==req for x in range(256)))
emit(bytes(x>=224 for x in range(256)))
for i in range(3):
    for req in (6,6,0,1):
        emit(tuple((x&req)==req for x in range(8)))
finish("guards",131424)
emit(bytes([1])*65536)
for tag in range(16):
    emit((bytes(2**tag)+bytes([1])*2**tag)*2**(15-tag))
finish("selection",1114112)

# Cartesian complements are unions of slabs. Every pair of nonparallel
# slabs intersects, and each axis still has a surviving position.
emit(343)
lengths=[k for j in range(7) for k in (1,2,3) if j+k<=7]
for widths in product(lengths,repeat=3):
    assert all(5>x for x in widths)
    emit(343-prod(widths))
finish("repair",5833)

# Generate clean residuals first. In each zone only bits 0,1 form one
# short component. All distinct groups of that zone obstruct one another.
def zones():
    for a in range(16):
        pieces=[a&3,a&4,a&8]
        n=sum(bool(z) for z in pieces)
        if n!=1: yield a,n,(0,)
    for a in (1,2,3,4,8):
        yield 0,0,(a,)
# Dilation 256. For each child the projected block-centre cutoff retains
# the complementary index intervals. Count the thickening by inclusion-exclusion.
def extent(active):
    totals=0
    corners=((128,128,128),(208,128,128),(408,248,128),(1028,328,288))
    boxes=[]
    for i,q in enumerate(corners):
        if active>>i&1:
            boxes.append([(-((128+256-x)//256)-1,(x+1+256-128)//256+1) for x in q])
    for k in range(1,len(boxes)+1):
        for subset in combinations(boxes,k):
            totals+=(-1)**(k+1)*prod(max(0,min(b for a,b in s)-max(a for a,b in s)+1)
                                      for s in zip(*subset))
    return totals
records={}
for (a,x,(u,)),(b,y,(v,)) in product(zones(),repeat=2):
    key=a+u+16*(b+v)
    assert key not in records
    p=int(a>0)+int(b>0)
    assert (a.bit_count()+b.bit_count())>=2*p
    records[key]=(a+16*b,tuple(t for t in (u,v*16) if t),x+y,extent(a)+extent(b),p)
assert len(records)==256
for i in range(256): emit(records[i])
for i in range(256):
    n=sum(bool(i&k) for k in (3,4,8,48,64,128))
    assert (128*256)**3-i.bit_count()>=2*10**7*256**2
    emit((i,(),n,128**3,0))
finish("inversion",512)

for x,z in product(range(8),repeat=2):
    # Multiplication of a Pauli word changes sign once per overlap.
    emit(prod(-1 if x&w and z&w else 1 for w in (1,2,4))==1)
finish("css",64)

# Compile the set of allowed successor indices by constructing consecutive
# words, then using their Cartesian products on transverse directions.
blocks=(16,17,16,17)
starts=[sum(blocks[:i]) for i in range(4)]
N=sum(blocks)
successor=[{x+1} for x in range(N)]
for x,k in zip(starts,blocks): successor[x+k-1]=set(starts)
for i in range(3):
    for j in range(3):
        for x in range(N):
            allowed=successor[x] if i==j else {x}
            emit(bytes(y in allowed for y in range(N)))
finish("bonds",9*N*N)
for a,b in product(lengths,repeat=2):
    emit(49-a*b)
finish("shell",324)

# Independent minimal floor witnesses by branch.
for witness in (None,(0,1000),None,(0,1000),
                None,(1,1000),(100,0),(100,0),
                (2,0),(2,0),(2,0),(2,0)):
    if witness is not None:
        x,y=witness
        assert 3*x+5*y>=5
    emit(witness)
# In the absence of a second point there are no consistent residual cases.
residual=set(product(range(2),repeat=3))-{(1,0,1)}
for row in product(range(2),repeat=4):
    emit(row[3]==1 and row[:3] in residual)
finish("cases",28)

# Inverse-first enumeration from the residual independent-set description.
pairs=list(combinations(range(4),2))
for graph in range(64):
    edges=[(1<<i)+(1<<j) for b,(i,j) in enumerate(pairs) if (graph>>b)&1]
    for ok in range(16):
        inverse={}
        for R in range(16):
            covered=0
            for e in edges:
                if (e&R)==e: covered|=e
            if R&ok&~covered: continue
            for T in range(16):
                if T&R or T&~ok: continue
                if any(e&T and (e&(R|T))==e for e in edges): continue
                assert (R|T) not in inverse
                inverse[R|T]=(R,T)
        emit([inverse[i] for i in range(16)])
finish("conflicts",16384)
for k in range(8):
    for j in range(3):
        emit((k.bit_count(),(1<<14) if k==0 and j!=1 else 0,0,k==j==0))
finish("energy",24)
print(json.dumps(results,sort_keys=True,indent=2))
