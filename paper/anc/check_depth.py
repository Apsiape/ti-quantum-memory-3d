"""Two complete parent letters at the primary lookup radius. No complete
block materialization. Also query a second-generation quantum pin.
"""
from pathlib import Path
from runpy import run_path
g=run_path(str(Path(__file__).with_name("planes.py")))
C=g["physical"](12,62)
L=C.layer
P=next(L.primaries()).__class__
term={u:(P((1,9,0)),0,0,0) for u in C.sites}
assert C.legal(term)
B=C.block(term)
assert C.inverse(B)==term
mid=1<<61
A={u:B(tuple(mid+x for x in u)) for u in C.sites}
assert C.legal(A)
F=C.block(A)
assert C.inverse(F)==A
assert F((0,0,0))[0].cells==()
u=2*17**3*2**14
v=(u*(L.h+1),)*3
q=F(v)[0].cells
assert len(q)==25
print("addresses", C.size, "sites", C.N, "inverses", 2, "cells", len(q))
