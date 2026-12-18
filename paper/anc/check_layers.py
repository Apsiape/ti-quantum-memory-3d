"""Engine 2. Geometric rectangle enumeration, gauge counting and transfer weights."""
from collections import Counter, defaultdict
from itertools import product
import fractions
import json

F=fractions.Fraction
# Each tuple lists the lengths' lower endpoints grouped by direction.
a=((0,3,6,12),(0,3,6,9),(0,3,6,9))
b=[((3,12),(0,9),(0,3)),((6,12),(6,9),(3,6)),((9,12),(9,12),(3,12))]
def lists(data):
    return [sorted(u for base in col for u in (base,base+1)) for col in data]
def lines(data):
    # Edges are unordered pairs of neighboring vertices.
    g=set()
    for t in range(3):
        cols=lists(data)
        cols[t]=range(cols[t][0],cols[t][-1]+1)
        for p in product(*cols):
            if p[t]>cols[t][0]:
                q=list(p)
                q[t]-=1
                g.add(tuple(sorted((tuple(q),p))))
    return g
def square_faces():
    for t in range(3):
        cols=lists(a)
        for k in range(3):
            if k!=t:
                cols[k]=range(cols[k][0],cols[k][-1])
        for xyz in product(*cols):
            steps=[(0,1)]*3
            steps[t]=(0,)
            vs=[tuple(x+dx for x,dx in zip(xyz,d)) for d in product(*steps)]
            yield [(vs[u],vs[v]) for u,v in ((0,1),(0,2),(1,3),(2,3))]
# All faces tile a sheet at a coordinate plane bounding a coarse box.
# A whole box boundary is a parity dependency. Each rod edge belongs
# to a rectangle (with a face fill in x when needed), and a pair of
# terminal points is joined by paths in all three rod carriers.
face_degree=Counter(e for sq in square_faces() for e in sq)
edges=list(face_degree)
vertices=Counter(p for e in edges for p in e)
assert all(len(col)>=2 for col in lists(a))
qx=vertices.copy()
xd=Counter({2:len(edges)})
zd=Counter()
zw=Counter({4:sum(face_degree.values())//4})
zverts=set(product((12,13),(9,10),(3,4)))
assert len(zverts)>1
zw[3]+=len(zverts)
total=len(edges)
gauge=0
for i,data in enumerate(b):
    assert all(len(col)>=2 for col in lists(data))
    rods=lines(data)
    deg=Counter(p for e in rods for p in e)
    assert zverts<=deg.keys()
    total+=len(deg)
    gauge+=len(deg)-1
    xd[int(i<2)]+=len(deg)
    zw[3 if i<2 else 2]+=len(rods)
    if i<2:
        assert set(rods)<=face_degree.keys()
        face_degree.update(rods)
        qx.update(deg.keys())
    zd.update(d+int(p in zverts) for p,d in deg.items())
zd.update(face_degree.values())
# Tree bits |V|-1 and one X seed translation. Z fixes residual
# horizontal cycles, q differences and one parent parity.
rx=len(vertices)-1+1
rz=len(edges)-len(vertices)+1+gauge+1
code=dict(n=total,rx=rx,rz=rz,free=total-rx-rz,wx=Counter(qx.values()),
          wz=zw,dx=xd,dz=zd,unit=0)

# Expand the supports into marked hyperedges, evaluating each term
# by a left-to-right transfer retaining three partial populations.
supports=[{0,5,8},{2,4,7,9},{3,4,5,6}]
def partition(pin):
    result=F(0)
    for active in product([0,1],repeat=3):
        v={(0,(0,0,0)):F(1)}
        for i in range(10):
            u=defaultdict(F)
            for (last,ns),w in v.items():
                if pin!=i:
                    u[0,ns]+=w
                if not last:
                    ns2=tuple(n+int(a and i in t) for n,a,t in zip(ns,active,supports))
                    u[1,ns2]+=w*F(2+i,500)
            v=u
        for (_,ns),w in v.items():
            for a,n in zip(active,ns):
                if a:
                    w*=F(n*n,37)
            result+=w
    return result
z=partition(None)
occupancy=[str(partition(i)/z) for i in range(10)]

# Spatial masks use precomputed adjacent pairs and parent bitmaps.
xs=[0,4,9,15,16,26,41,9,12,33]
ys=[0,0,1,1,3,6,0,8,17,16]
relations=[(1<<i)|(1<<j) for i in range(10) for j in range(i)
           if abs(xs[i]-xs[j])<9 and abs(ys[i]-ys[j])<9]
squares=[]
for i in range(10):
    x,y=xs[i]>>2,ys[i]>>2
    squares.append(sum(1<<((9+y+dy)*32+9+x+dx) for dx in (-1,0,1) for dy in (-1,0,1)))
offsets=[32*i+j for i in range(-2,3) for j in range(-2,3)]
table=Counter()
for bits in range(1<<10):
    keep=0
    for pair in relations:
        if pair&bits==pair:
            keep|=pair
    area=0
    for i,sq in enumerate(squares):
        if keep&(1<<i):
            area|=sq
    m=area.bit_count()
    nc=0
    while area:
        nc+=1
        seen=area&-area
        while True:
            larger=seen
            for d in offsets:
                larger|=seen<<d if d>=0 else seen>>(-d)
            if seen==larger&area:
                break
            seen=larger&area
        area^=seen
    table[keep.bit_count(),m,nc]+=1

# Invert the interval congruence instead of searching. The least digit n
# determines m-n; adding B to L only increments this by one.
bands=[]
for h in (2,4,8):
    for k in (1,2,3):
        B=h**k
        extra=(B-1)//(h-1)
        inv=pow(extra,-1,B)
        stat=0
        least=B*B
        for r in range(B):
            n=r*inv%B
            m=B**2+(r-n*extra)//B
            assert n<=m and B*m+n*extra==B**3+r
            stat+=(m-n)**2+n**2
            least=min(least,m-n)
        bands.append([h,k,B,B+extra,stat,least])
steps=[[[2**((i+t)//4)*int((i+t)%4==j) for j in range(4)] for t in range(25)]
       for i in range(4)]
# Direct rational linear system for the forced orbit; there are 26 unknowns.
mat=[]
for t in range(12):
    for c in range(2):
        row=[F(0)]*27
        row[2*t+2+c]=F(1)
        row[2*t]=F(-2+c)
        row[2*t+1]=F(-1-c)
        row[-1]=F(t+1) if c==0 else F((-1)**t,t+1)
        mat.append(row)
mat.append([F(1),F(-1)]+[F(0)]*25)
mat.append([F(0)]*24+[F(1),F(1),F(0)])
for j in range(26):
    k=next(i for i in range(j,26) if mat[i][j])
    mat[j],mat[k]=mat[k],mat[j]
    mat[j]=[v/mat[j][j] for v in mat[j]]
    for i in range(26):
        if i!=j and mat[i][j]:
            mat[i]=[a-mat[i][j]*b for a,b in zip(mat[i],mat[j])]
trajectory=[[str(mat[2*i+j][-1]) for j in range(2)] for i in range(13)]
# Construct an explicit proof by squares. The differences between
# observations are cycles after attaching two short joins on q carriers.
# Push the cycles onto x=3, y=0, z=0 successively.
def segment(p,q):
    return tuple(sorted((p,q)))
def move(p,i,z):
    a=list(p)
    a[i]=z
    return tuple(a)
def walk(p,q,order):
    out=set()
    for i in order:
        while p[i]!=q[i]:
            r=move(p,i,p[i]+(1 if q[i]>p[i] else -1))
            out.add(segment(p,r))
            p=r
    assert p==q
    return out
def four_cycle(p,q,s,t):
    return {segment(p,q),segment(s,t),segment(p,s),segment(q,t)}
start=(3,0,0)
end=(6,6,6)
pin=[{3,4,6,7},{0,1,6,7},{0,1,6,7}]
faces={frozenset(f) for f in square_faces()}
ref=walk(start,end,[0,1,2])
relative=Counter()
for k in range(8):
    u=tuple(x+((k>>i)&1) for i,x in enumerate(start))
    v=tuple(x+((k>>i)&1) for i,x in enumerate(end))
    for i in range(3):
        for h in (1,2):
            path=walk(u,v,[i,(i+h)%3,(i+2*h)%3])
            assert path<=face_degree.keys()
            # Parent logical is nontrivial: the X word v1+v3 on the
            # two entire q layers commutes with all Z and intersects once.
            delta=path^ref
            relative[len(delta)+len({(1,start),(2,end)} ^ {(1,u),(2,v)})]+=1
            for a0,a1,carrier in [(u,start,b[0]),(v,end,b[1])]:
                joins=walk(a0,a1,[2,1,0])
                assert joins<=lines(carrier)
                delta^=joins
            for axis0,plane in enumerate(start):
                for p,q in list(delta):
                    if p[axis0]!=q[axis0]:
                        continue
                    while p[axis0]!=plane:
                        nextval=p[axis0]+(1 if plane>p[axis0] else -1)
                        s,t=move(p,axis0,nextval),move(q,axis0,nextval)
                        face=four_cycle(p,q,s,t)
                        assert frozenset(face) in faces
                        assert any(p[d]==q[d]==s[d] and s[d] in pin[d] for d in range(3))
                        delta^=face
                        p,q=s,t
            assert not delta
with open("check_layers.run.json","w",encoding="utf-8") as dest:
    json.dump(dict(code=code,gas=str(z),occupancy=occupancy,
                   gaps=[list(k)+[v] for k,v in sorted(table.items())],
                   bands=bands,markers=steps,trajectory=trajectory,
                   mesh_cases=sum(relative.values()),relative_weights=relative),
              dest,sort_keys=True,indent=2)
    dest.write("\n")

