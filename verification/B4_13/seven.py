"""Exhaustive degree check on the four tail vertices and an integer relaxation of (16)-(17)."""
from itertools import combinations,product
if not __debug__: raise SystemExit("Remove -O")

def four():
    counts=[0,0,0]
    for entries in product((0,1,2),repeat=6):
        out=[0]*4
        for (i,j),digit in zip(combinations(range(4),2),entries):
            if digit: out[i if digit==1 else j]+=1
        d=sorted(out,reverse=True)
        u=[2**x-1 for x in d]
        F=11-sum(u)
        assert F>=0
        if d[0]==3:
            assert u[3]<=F and sum(u[2:])<=1+F and sum(u[1:])<=4+F
            counts[0]+=1
        elif d[2]<2:
            if d[1]==2:
                assert F>=3 and sum(u[2:])<=2 and sum(u[1:])<=5
            else:
                assert sum(u[1:])<=3 and F>=5
            counts[1]+=1
        else:
            assert d==[2,2,2,0] and F==2
            counts[2]+=1
    assert sum(counts)==729
    print("four-vertex graphs",*counts)

def integer():
    # Enumerate the necessary scalar ranges, not graph realizability.
    checks=0
    for r in range(1,25):
        worst=0
        for s in range(r+1,4*r):
            for c in range(max(s,2*r),4*r):
                for t in range(s,c+1):
                    L=s+t+c
                    g1=min(4*r-c,s-3*r)
                    if g1>0:
                        assert 2*g1<=r and 16*r+L>=23*r+3*g1
                    worst=max(worst,g1)
                    if L>=7*r: continue
                    for h,ub in enumerate([(L+c)//2-4*r,L-(s+16*r+2)//3,L-6*r],1):
                        e=min(r,ub)
                        if e<=0: continue
                        g=min(4*r-c,s-r,3*r+e-c,5*r+2*e-L)
                        if g>0:
                            assert h<3 and 2*g<=r and 18*r+L>=23*r+3*g
                            if h==2: assert 4*g<=r
                        worst=max(worst,g)
                        checks+=1
        assert worst<=r//2
        if r==1: assert worst==0
    print("positive-error profiles",checks,"r=1..24")

four()
integer()
print("PASS")
