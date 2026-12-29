"""Direct rectangle checks of both q=4 examples. Run in the B4_9 folder."""
from functools import cache
from cross import terms,oracle
from background.check48 import mask,union,bits
def audit_matrix(mode):
    q=4
    # Generate each literal test from the original rectangle model, not
    # from its evaluated answer. Verify against the intended Boolean function.
    g=(1<<q)-1;n=3*g
    markers=[(j,(1<<g)-1) for j in range(g,n)]+[(j,1<<i) for j in range(g) for i in range(g,n)]
    l=n+len(markers);U=(1<<l)-1;F=((1<<(2*n))-1)<<l
    W=[(1<<i)|mask(n+j for j,(v,P) in enumerate(markers) if v==i) for i in range(n)]
    spill=[mask(n+j for j,(v,P) in enumerate(markers) if P>>i&1) for i in range(n)]
    atoms=[W[i]|(1<<(l+2*i+b))|(spill[i] if b==0 else 0) for i in range(n) for b in (0,1)]
    R=[(U^W[i])|F|(1<<(l+2*n+i)) for i in range(n)]
    base=[(1<<i)|(1<<(i+n)) for i in range(n)]+[1<<(2*n+j) for j in range(2*n)]
    @cache
    def legal(inside):
        return union(a for a in atoms+R if a&inside==a)
    def cover(cols,family):
        res=[0]*len(cols)
        for B in family:
            allowed=-1
            for i in bits(B):allowed&=cols[i]
            p=legal(allowed)
            for i in bits(B):res[i]|=p
        return res
    count=0
    for i_bit,t in zip((1,2,3,0),terms(mode)):
        checks=[union(atoms[2*j] for j,(p,N) in enumerate(t)
                      if not ((p>>i&1 and b==1) or ((N>>i)&1 and b==0)))
                for i in range(n) for b in (0,1)]
        assert mask(i for i in range(n) if checks[2*i]!=checks[2*i+1])==union(p|N for p,N in t)
        targets=[R[g]|(1<<n)]*n+[R[g]]*n+checks
        fixed=cover(targets,base)
        assert fixed[n:]==targets[n:]
        assert all(c==R[g] for c in fixed[:n])
        samples=range(1<<g)
        for x in samples:
            # The base covers every check and paired column. The only
            # missing entry per target column is the shared marker.
            allowed=targets[0]
            for i in range(n):
                allowed &= checks[2*i+1-(x>>i&1)]
            result=bool(legal(allowed)&(1<<n))
            assert result==bool((oracle(x,mode)>>i_bit)&1)
            count+=1
    print('literal matrix tests g',g,'answers',count)


for mode in ('A','B'):
    print(mode)
    audit_matrix(mode)
print('PASS')
