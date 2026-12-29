"""Verify nonnegative rational combinations of the stated inequalities.
Run with --generate only to rebuild the supplied certificates (requires SciPy).
Verification itself uses the standard library. No floating point tolerance is used.
"""
from fractions import Fraction as F
from pathlib import Path
import json,sys
if not __debug__: raise SystemExit("Remove -O")
class Form(tuple):
    def __add__(self,b): return Form(x+y for x,y in zip(self,b))
    def __neg__(self): return self*(-1)
    def __sub__(self,b): return self+-b
    def __mul__(self,b): return Form(x*b for x in self)
    __rmul__=__mul__
    def __truediv__(self,b): return self*F(1,b)
labels="s t c D ds dt dc E B gamma unit".split()
zero=Form([F(0)]*len(labels))
s,t,c,D,ds,dt,dc,E,B,g,w=[Form(F(i==j) for i in range(len(labels))) for j in range(len(labels))]
L=s+t+c
slacks=[s,t,c]
d=[ds,dt,dc]
q=[ds+dt+dc-a-D for a in d]
# Every form is interpreted as <=0. The last variable w represents A, or r in m=7.
base=[-s,s-t,t-c,D-L,-E,c-B,D-s-B,-w,-g]
for j in range(3):
    base += [-d[j],d[j]-D,d[j]-L+slacks[j],D-d[j]-slacks[j],-q[j]]
cert_path=Path(__file__).with_name("weights.json")
build="--generate" in sys.argv
cert={} if build else json.loads(cert_path.read_text())
seen=set()
def prove(name,rows,goal):
    assert name not in seen
    seen.add(name)
    if build:
        import numpy as np
        from scipy.optimize import linprog
        res=linprog(np.ones(len(rows)),A_eq=np.array(rows,dtype=float).T,
                    b_eq=np.array(goal,dtype=float),bounds=(0,None),method="highs")
        assert res.success,(name,res.message)
        cert[name]={str(i):str(F(float(a)).limit_denominator(10**6))
                    for i,a in enumerate(res.x) if a>1.e-10}
    total=zero
    for k,a in cert[name].items():
        assert F(a)>=0
        total=total+F(a)*rows[int(k)]
    assert total==goal,(name,total,goal)
def active(mask,theta):
    pos=[j for j in range(3) if mask>>j&1]
    rows=[E-D+theta]
    for j in range(3):
        rows.append(theta-q[j] if j in pos else q[j]-theta)
    rows.append(E-sum([q[j]-theta for j in pos],zero))
    return rows
# A generic gap <= A/8 needs no other conditions than Delta >= A.
prove("small_gap",base+[g-w/8],13*g-2*(w+L))
prove("dominant_E0",base+[w/8-c,g-w/4+B],7*g-w-L)
prove("dominant_positive",base+[g-w/2+B,g-w/4-E+B,E-D+w/4],7*g-w-L)
prove("other_table",base+[g-3*w/16+c,g-w/16-s-t+c],8*g-w)
prove("cycle_max_d",base+[g-dc-w/8-E+L,E-w/8,w/8-c],8*g-w)
for mask in range(1,8):
    # Directly use (3), (5), (12) and (14) without first simplifying to (9).
    rows=base+active(mask,w/4)+[w/8-c,E-w/8,g-3*w/8-E+B,g-w/2-2*E+L]
    prove("cycle_"+str(mask),rows,13*g-2*(9*w/8+L))
    rows=base+active(mask,4*w)+[2*w-c,E-w,g-4*w+B,g-3*w-E+B,g-5*w-2*E+L]
    prove("seven_gap_"+str(mask),rows,2*g-w)
    prove("seven_cost_"+str(mask),rows,3*g+5*w-L)
rows=base+[2*w-c,g-4*w+B,g-w-E+B,E-D+4*w]
prove("seven_dom_gap",rows,2*g-w)
prove("seven_dom_cost",rows,3*g+9*w-L)
if build: cert_path.write_text(json.dumps(cert,indent=2,sort_keys=True)+"\n")
assert seen==set(cert)
print("exact rational certificates",len(seen))
print("PASS")
