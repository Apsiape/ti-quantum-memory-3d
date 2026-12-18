"""Finite identity checks, engine II. Reads no inputs."""
from pathlib import Path
from itertools import combinations, product
from hashlib import sha256
import math
import cmath
import json


def fingerprint(obj):
    return sha256(json.dumps(obj).encode("ascii")).hexdigest()


def pattern_test():
    # Start with observation arcs, not with an enumeration of atom differences.
    anchors = (0,1,2,3,4,5,6,7,1,6)
    index_sets = [set(j for j,p in enumerate(anchors) if p in {(a+i)%8 for i in (-2,-1,0,1)})
                  for a in range(8)]
    # Inclusion-exclusion of the union of downsets of these observation arcs.
    # For a single arc its combined contribution is just the observed restriction.
    union = {}
    for k in range(1,9):
        for selected in combinations(index_sets,k):
            common = set.intersection(*selected)
            if common:
                key = sum(2**j for j in common)
                union[key] = union.get(key,0) + (1 if k%2 else -1)
    domains = [m for m in range(1,1024) if any((m | n)==n for n in union)]
    coeff = []
    fragments = {}
    right_half = {}
    transfers = []
    for mask in range(1024):
        on = set(j for j in range(10) if mask & 2**j)
        edges = {(j,(j+1)%8) for j in on if j<8}
        sites = set(anchors[j] for j in on) | {t for _,t in edges}
        data = [int(i in sites) + 4*int((i,(i+1)%8) in edges)
                + 2*int(((i-1)%8,i) in edges) for i in range(8)]
        counts = {}
        right_half[mask] = {}
        for i in range(8):
            word = (i%2,) + tuple(data[x%8] for x in range(i-1,i+2))
            if sum(word[1:]):
                counts[word] = counts.get(word,0)+1
                if i >= 4:
                    right_half[mask][word] = right_half[mask].get(word,0)+1
        degeneracy = 0
        for assignments in product((0,1), repeat=len(sites)):
            f = dict(zip(sorted(sites), assignments))
            degeneracy += int(all(f[u]==f[v] for u,v in edges))
        fragments[mask] = counts, int(math.log2(degeneracy))
        by_restriction = {}
        for n,mu in union.items():
            key = mask & n
            by_restriction[key] = by_restriction.get(key,0)+mu
        coeff.append([by_restriction.get(m,0) for m in domains])
    report = []
    representatives = set()
    for mask, row in enumerate(coeff):
        # All terms whose first anchor is in the right half depend on that half
        # alone. Its isolated count minus its true centre count is the left flux.
        isolated = fragments[mask & (240+512)][0]
        right = right_half[mask]
        changed = sorted((w,isolated.get(w,0)-right.get(w,0)) for w in set(isolated)|set(right))
        transfers.append([item for item in changed if item[1]])
        hist = dict(fragments[mask][0])
        dim = 0
        for j,n in enumerate(domains):
            c = 256-row[j]
            assert 0 <= c <= 512
            term,logical = fragments[n]
            dim += logical*c
            for word, howmany in term.items():
                hist[word] = hist.get(word,0)+howmany*c
        representatives.add(fingerprint(sorted(hist.items())))
        report.append([dim]+row)
    assert len(representatives) == 1
    maximum = sum(512*fragments[x][1] for x in domains)
    # Count assignments on constrained paths by propagating bit pairs.
    views = []
    for ends in ((0,1),(0,0)):
        neighbourhoods = []
        multiplicity = 1
        for line in (0,1):
            p = [5]*15+[1]+[0]*16
            p[0] += 2*(ends[0]==line)
            p[15] += 2*(ends[1]==line)
            neighbourhoods.extend((i%2,p[i-1],p[i],p[(i+1)%32]) for i in range(32))
            multiplicity *= sum(1 for bit in (0,1) if not bit or line not in ends)
        assert multiplicity == (1 if ends[0]!=ends[1] else 2)
        views.append(fingerprint(sorted(neighbourhoods)))
    assert views[0]==views[1]
    ranks = [r[0] for r in report]
    assert maximum>=max(ranks)
    return {"cap":maximum,"rank_range":[min(ranks),max(ranks)],"pins":views[1],
            "table":fingerprint(report),"hist":representatives.pop(),
            "flux":fingerprint(transfers),"transfers":len([x for x in transfers if len(x)>0]),
            "cases":len(report),"nonblank_words":len(hist),"local_subsets":len(domains)}


def rounded(values):
    return [[int(round(v.real*1e10)),int(round(v.imag*1e10))] for v in values]


def operator_test():
    # Evolve basis vectors. Label every partial walk by the set of perturbations
    # actually used. The stationary diagonal is the sum of two independent fields.
    states = list(product(range(2),repeat=2))
    def e(bits):
        x,y = bits
        return (1-2*x)*.2+(1-2*y)*.3
    entries = [dict() for _ in range(8)]
    for src in states:
        layer = {(src,0):math.exp(e(src)/2)}
        for order in range(51):
            nxt = {}
            for (state,seen),amplitude in layer.items():
                x,y = state
                idx = (state,src)
                entries[seen][idx] = entries[seen].get(idx,0)+amplitude*math.exp(e(state)/2)
                for target,bit,element in [(state,0,e(state)),((1-x,y),1,.02),
                                           ((x,1-y),2,.03),((1-x,1-y),4,.012j*(-1)**x)]:
                    h = (target,seen | bit)
                    nxt[h] = nxt.get(h,0)-amplitude*element/(order+1)
            layer = nxt
    pairs = list(product(states,repeat=2))
    def mat(mask,i,j):
        return entries[mask].get((i,j),0)
    # Explicit independence polynomial, with polymer 3 forbidden.
    x = .15
    w = [1-3*x-x*x-x**3,1,1-x,1-x,1,1,1,1]
    assert min(w)>0
    result = []
    for i,j in pairs:
        def positive(n,a,b):
            return mat(n,a,b)+(x**bin(n).count("1") if a==b else 0)
        for n in (1,2,4,5,6,7):
            assert positive(n,i,i).real > sum(abs(positive(n,i,v)) for v in states if v!=i)
            assert abs(positive(n,i,j)-positive(n,j,i).conjugate()) < 1e-12
        total = w[0]*int(i==j)+sum(positive(1,i,v)*positive(2,v,j) for v in states)
        total += (1-x)*(positive(1,i,j)+positive(2,i,j))
        total += sum(positive(n,i,j) for n in (4,5,6,7))
        assert abs(total-sum(mat(n,i,j) for n in range(8)))<1e-12
        result.append(total)
    return {"pieces":fingerprint([rounded(mat(n,i,j) for i,j in pairs) for n in range(8)]),
            "kernel":rounded(result),"positive_weights":[round(t*1e10) for t in w]}


def thermal_test():
    # Detailed balance in the pair-of-frequencies representation.
    energies = [0,4/10,19/10]
    entries = {(0,0):1,(1,1):-1,(1,0):-.7j,(0,1):.7j,(2,1):.3,(1,2):.3,(2,0):1,(0,2):1}
    roots = [math.exp(-.65*e) for e in energies]
    out = []
    for delay in [-1,-2/5,0,1/4,1]:
        terms = []
        for i,j in product(range(3), repeat=2):
            m = 0j
            for k in range(3):
                p = energies[k]-energies[i]
                q = energies[k]-energies[j]
                envelope = math.exp(-.7*(p*p+q*q)-.325*(p+q))
                m += entries.get((i,k),0)*entries.get((k,j),0)*envelope*cmath.exp(1j*delay*(q-p))
            a,b = roots[i],roots[j]
            off = -.5*(a-b)**2*m
            h = .5j*(b-a)/(a+b)*m
            assert abs(off-1j*h*(b*b-a*a)) < 1e-14
            terms.append(off)
        assert sum(abs(x) for x in terms) > .001
        out.append(rounded(terms))
    return fingerprint(out)


if __name__=="__main__":
    report={"padding":pattern_test(),"gas":operator_test(),"bath":thermal_test()}
    Path(__file__).with_suffix(".run.json").write_text(json.dumps(report,sort_keys=True,indent=2)+"\n",encoding="utf-8")
