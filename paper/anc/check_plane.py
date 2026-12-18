"""First engine. Evaluate gates, enumerate words, flood fill and project boxes."""
import hashlib, json, runpy
from itertools import product,combinations
from pathlib import Path
def source(s):
    return runpy.run_path(str(Path(__file__).with_name(s+".py")))
g=source("planes")
m=source("material")
P,H=m["Primary"],m["Header"]
cube,step=g["cube"],m["step"]
def out(x):
    d.update((repr(x)+"\n").encode("ascii"))
results={}
def finish(key,n):
    global d
    results[key]=[n,d.hexdigest()]
    d=hashlib.sha256()
d=hashlib.sha256()

ncase=0
for n in range(1,6):
    b=1<<n
    words=[tuple(m["at"](n,t,i) for i in range(m["length"](n,t))) for t in range(1+72*n)]
    v=[1]*len(words)
    for t,w in enumerate(words):
        out(w)
        ncase+=len(w)
    for h in range(1,18):
        v=[sum(v[k] for k in w) for w in words]
        ex=set()
        for i in range(8*n):
            z=v[9*i+1]-v[9*i+9]
            assert z==1<<((h-1)*i//8)
            ex.add(z.bit_length()-1)
        e=sorted(ex|{n*h})
        assert max(y-x for x,y in zip(e,e[1:]))<=n+(h+6)//8
        assert min(v)==b**h and max(v)*b<=(b+32)*b**h
        out(tuple(v))
finish("intervals",ncase)
for left,right in product((16,17,32,33),repeat=2):
    seq=[m["colour"](i,w//16*16) for w in (left,right) for i in range(w)]
    assert all(len(set(seq[i:i+9]))==9 for i in range(len(seq)-8))
    out(tuple(seq))
for z in range(-1,4):
    out(tuple(m["marker"](z,u) for u in product(range(3),repeat=3)))
finish("resets_and_marks",21)

# True physical lookup for terminal children, with only the radius reduced.
A=m["Layer"](62,radius=1)
C=g["Circuit"](1,A)
def terminal(bits):
    return {u:(P(tuple(bits[3*i+1+x] for i,x in enumerate(u))),0,0,0) for u in C.sites}
def check(a):
    v=C.evaluate(C.inputs(a))
    ans=C.legal(a)
    assert ans==(v[C.accept]==1)
    return ans
for bits in product((0,1),repeat=9):
    a=terminal(bits)
    assert check(a)
    F=C.block(a)
    assert C.inverse(F)==a
    out(tuple(F((i,0,0))[0].types[0] for i in (0,1,A.b-1)))
a=terminal((0,)*9)
for u in C.sites:
    for j in range(4):
        v=list(a[u])
        v[j]=P((1,1,1)) if j==0 else 1
        assert not check({**a,u:tuple(v)})
        out(False)
F=C.block(a)
a1={u:F(tuple(x+1 for x in u)) for u in C.sites}
assert check(a1)
for u in C.sites:
    for j in (1,2,3):
        v=list(a1[u])
        v[j]=int(v[j]==0)
        assert not check({**a1,u:tuple(v)})
        out(False)
finish("blocks",512+108+81)

def check_headers():
    # Opcode 10 uses the lookup cube even for a terminal centre. Test it
    # directly, independently of whether the primary patch gate would pass.
    parent=terminal((1,)*9)
    child=C.block(parent)
    T=H(False,0,(1,1,1),())
    terminal_list=tuple(parent[u][0] for u in C.sites)
    active_list=tuple(child(m["plus"](u,(1,1,1)))[0] for u in C.sites)
    p=active_list[C.N//2]
    # The offsets 0,1,2 are their own residue colours.
    active_header=H(True,p.mark,p.types,tuple((q.types,q.offset,q.cells) for q in active_list))
    for seq,other,header in ((terminal_list,active_list,T),
                             (active_list,terminal_list,active_header)):
        got=C.op("output",seq,0)
        assert got==header
        out(1+int(got.active))
        for i in range(C.N):
            if i==C.N//2: continue
            mixed=seq[:i]+(other[i],)+seq[i+1:]
            got=C.op("output",mixed,0)
            assert got==0, ("mixed modes",seq[i].active,i,got)
            out(got)

    # A full list can also contain sites outside the radius-12 lookup.
    layer=m["Layer"](62)
    for d in (12,13):
        patch=dict.fromkeys(cube(13),terminal_list[0])
        patch[step(0,d)]=active_list[0]
        got=layer.output(patch)
        assert got==(0 if d==12 else T)
        out(got==T)

    # A mixed list on wire 53, with the actual primary inputs unchanged.
    # Force the entire output plane to each candidate value in turn.
    data=C.inputs(parent)
    data[53]=(active_list[0],)+terminal_list[1:]
    words=C.evaluate(data)
    gate=(53,54,1801)
    assert C.tag(child(gate)[0])==10 and words[1801]==0
    for candidate in (0,T):
        letter={}
        for u in C.sites:
            v=m["plus"](gate,u)
            fields=tuple(candidate if i==1801 else words[i] for i in v)
            letter[u]=(child(v)[0],*fields)
        ok=check(letter)  # Direct legality and circuit acceptance.
        assert ok==(candidate==0)
        out(ok)
check_headers()
finish("headers",2*27+2+2)
w=C.evaluate(C.inputs(a))
for z,(op,x,y) in enumerate(C.gates,4*C.N):
    p=A.child(w[C.out],(x,y,z))
    assert C.wire_test(p,w[x],w[y],w[z])
    assert not C.wire_test(p,w[x],w[y],int(w[z]==0))
    out((z,x,y,g["OPS"].index(op)+1))
for face in C.faces: out(sorted(face))
finish("net",len(C.gates))
# All weak order/equality patterns of three indices with padding and named addresses.
V=(0,1,2,C.accept,C.out,C.size,C.size+1,C.size+2)
num=0
for v in product(V,repeat=3):
    p=A.child(w[C.out],v)
    out(bytes(bool(C.local(p,t)) for t in range(256)))
    num+=256
out(bytes(bool(C.local(a[(0,0,0)][0],t)) for t in range(256)))
for i in range(3):
    for wrap,port in product(range(2),repeat=2):
        t=[0]*3
        t[i]=A.b-1 if wrap else 0
        x,y=min(C.faces[i]) if port else (0,0)
        t[(i+1)%3]=x
        t[(i+2)%3]=y
        p=A.child(w[C.out],tuple(t))
        q=A.child(w[C.out],tuple(0 if j==i else t[j] for j in range(3)))
        out(tuple(bool(C.edge(i,p,q,z)) for z in range(8)))
finish("guards",num+256+96)
full=(1<<len(g["OPS"]))-1
for t in range(17):
    # Bit k = alternative k passes. All truth assignments, even infeasible ones.
    live=sum((t==i)<<i for i in range(1,17))>>1
    out(bytes((x&live)==live for x in range(full+1)))
finish("selection",17*(full+1))

# Exhaust all intersections with a box of side at most three, including empty.
spans=[range(i,i+j) for i in range(7) for j in range(1,min(3,7-i)+1)]
V=set(product(range(7),repeat=3))
G={p:{m["plus"](p,step(i,j)) for i in range(3) for j in (1,-1)}&V for p in V}
for cuts in [None,*product(spans,repeat=3)]:
    remaining=V-(set(product(*cuts)) if cuts else set())
    q=[next(iter(remaining))]
    remaining.remove(q[0])
    for p in q:
        for x in G[p]&remaining:
            remaining.remove(x)
            q.append(x)
    assert not remaining
    # Radius-one stencil around the reported point.
    assert set(product(range(1,6),repeat=3)).intersection(q)
    out(len(q))
finish("repair",1+len(spans)**3)

b=256
side=128
M=10**7
points=[(128+u+x,128+y,128+z) for u in (0,60*b)
        for x,y,z in ((0,0,0),(80,0,0),(280,120,0),(900,200,160))]
def dist(x,y):
    return max(abs(u-v) for u,v in zip(x,y))
def groups(S,t):
    S=set(S)
    while S:
        q=[S.pop()]
        for x in q:
            for y in list(S):
                if dist(x,y)<=t+1:
                    q.append(y)
                    S.remove(y)
        yield tuple(sorted(q))
def proj(p):
    return {(x%side,y%side,z%side)
            for x,y,z in product(*(range(v//b-2,v//b+3) for v in p))
            if max(max(0,abs(2*v+1-b*(2*j+1))-1) for v,j in zip(p,(x,y,z)))<=2*b}
def mask(S):
    return sum(1<<points.index(x) for x in S)
def cells(k):
    return {p for i,p in enumerate(points) if k>>i&1}
def process(S,t):
    F=list(groups(S,100))
    E=[f for f in F if not t and
       all(dist(x,y)>4*b+1 for x in f for y in S-set(f))]
    Y=S-{p for f in E for p in f}
    children=list(groups(Y,100))
    if t:
        G=set()
        v=side**3
        p=0
        nt=(side*b)**3-len(Y)
    else:
        G=set().union(*(proj(x) for x in Y))
        v=len({tuple((u+d)%side for u,d in zip(x,q)) for x in G for q in cube(1)})
        # Each occupied zone fits inside diameter 40; zones are separated by >40.
        p=len({int(30<x[0]<90) for x in G})
        nt=0
        # The strip fixes all residual defects. Rebuild outside it by the regular rule.
        assert all(tuple(v//b for v in x) in G for x in Y)
    cost=max(M,v) if v else 0
    assert 10*b*b*cost<=6*b*b*len(children)*M+5*nt
    assert len(Y)>=2*p
    return mask(Y),tuple(sorted(mask(f) for f in E)),len(children),v,p
for t in (False,True):
    graph={}
    for k in range(256):
        R=process(cells(k),t)
        graph.setdefault(R[0],set()).add(k)
        out(R)
    for base,S in graph.items():
        assert base in S
        # Build every compatible set independently at this residual record.
        allowed=[a for a in range(1,256) if not a&base and not t and
                 len(list(groups(cells(a),100)))==1 and
                 all(dist(x,y)>4*b+1 for x in cells(a) for y in cells(base))]
        built={base}
        for a in allowed:
            built|={x|a for x in built if all(dist(u,v)>4*b+1
                     for u in cells(a) for v in cells(x))}
        assert built==S
finish("inversion",512)

# All CSS stars on up to three co-located qubits with one X and one Z.
for a,b in product(range(8),repeat=2):
    def row(mask):
        return tuple(((0,0,0),i) for i in range(3) if mask>>i&1)
    q=(("Q",()),)*3+(("X",row(a)),("Z",row(b)))
    ok=m["css"]({m["O"]:q})
    out(ok)
    if ok:
        for exchange in (False,True):
            data=m["half"]({m["O"]:q},1,lambda u:u,lambda u:u,exchange,
                           ((0,0,0),(2,2,2)))
            assert m["css"](data)
finish("css",64)

# Primary bonds at both lengths, both axes of change and equal-length aliases.
B=m["Layer"](62,1)
B.b,B.n=16,4
cases=0
for i in range(3):
    for j in range(3):
        v=step(i)
        def choices(side):
            for t in (0,1,9,287):
                header=H(False,0,step(j,t),())
                for off in range(m["length"](4,t)):
                    coord=step(j,off) if i==j else m["plus"](step(j,off),step(i,side))
                    yield B.child(header,coord)
        left,right=list(choices(0)),list(choices(1))
        for p in left:
            out(bytes(B.valid({m["O"]:p,v:q}) for q in right))
            cases+=len(right)
finish("bonds",cases)

# Test the complement of all rectangular cuts of a transverse slice.
for I,J in product(spans,repeat=2):
    s=set(product(range(7),repeat=2))-set(product(I,J))
    Q=[min(s)]
    s.remove(Q[0])
    for x,y in Q:
        for q in ((x-1,y),(x+1,y),(x,y-1),(x,y+1)):
            if q in s:
                s.remove(q)
                Q.append(q)
    assert not s
    out(len(Q))
finish("shell",len(spans)**2)

# Exhaust the floor cases and the local boundary alternative.
# 0,1,2 = no, one, at least two residual components.
# n=1 further splits by size. t=1 means terminal exterior.
for number,large,t in product(range(3),range(2),range(2)):
    if number==0 and not t or number==1 and not large and not t:
        out(None)
        continue
    scaled=number if not large or number!=1 else 100
    # C_t n_t/b^3 in units M, using only the weakest terminal witness.
    term=1000*int(number==0 or number==1 and not large)
    assert 3*scaled+5*term>=5
    out((scaled,term))
for small,near,active,boundary in product(range(2),repeat=4):
    eligible=small and not near and active
    # At a selected boundary, absence of a second point forces the three flags.
    absent=not boundary
    possible=(not absent or (small and not near and active))
    out(bool(possible and not eligible))
finish("cases",28)

# Forward erasure on every simple graph of four components. An eligibility
# bit combines the size, active shell and fixed unary insertion checks.
pairs=list(combinations(range(4),2))
for graph in range(64):
    near=[0]*4
    for k,(j,l) in enumerate(pairs):
        if graph>>k&1:
            near[j]|=1<<l
            near[l]|=1<<j
    for ok in range(16):
        images=[]
        for S in range(16):
            removed=sum(1<<i for i in range(4) if ok&S&(1<<i) and near[i]&S==0)
            R=S^removed
            assert not any(ok&R&(1<<i) and not near[i]&R for i in range(4))
            images.append((R,removed))
        out(images)
finish("conflicts",16384)

# Actual window entries over constant terminal letters. Change one neighbour
# on any subset of the three positive axes, one site at the radius-10 cutoff,
# or one site just outside it. The latter can invalidate only the pure term.
O=(0,0,0)
clean=terminal((0,)*9)
alt=terminal((1,)*9)
W={u:clean for u in cube(11)}
assert C.legal(alt) and C.legal(clean)
for mask in range(8):
    for i in range(3): W[step(i)]=alt if mask>>i&1 else clean
    for cut in (-1,10,11):
        W[step(0,10)]=alt if cut==10 else clean
        W[step(0,11)]=alt if cut==11 else clean
        penalty,rows,mark,index=A.energy(C,W,11)
        if rows:
            assert all(row==("Z",((O,i),)) for i,row in enumerate(rows))
        out((penalty,len(rows),mark,index is not None))
finish("energy",24)
print(json.dumps(results,sort_keys=True,indent=2))
