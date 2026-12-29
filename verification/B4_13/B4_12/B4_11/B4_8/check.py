"""B4.8 checks. Python >=3.10. Use python -B check.py (no -O)."""
from itertools import combinations,permutations,product
from collections import Counter
from functools import cache
from math import comb
if not __debug__:raise SystemExit('remove -O')

def bits(x):
    while x:
        yield (x&-x).bit_length()-1
        x &= x-1
def mask(it):
    v=0
    for i in it:v|=1<<i
    return v
def union(it):
    v=0
    for i in it:v|=i
    return v
def group(i,r):
    return ((1<<r)-1)<<((i-1)*r)
def terms(q,r):
    # Each term (p,n) asks for source p to be hit, and all of mask n to miss.
    N=(1<<q)-1
    out=[[] for _ in range(q)]
    def add(b,i,absent):
        for p in bits(group(i,r)):out[b].append((p,absent))
    high=mask(range(4*r,N*r))
    for i in range(5,N+1):
        for b in bits(i):add(b,i,mask(range(i*r,N*r)))
    add(0,3,high);add(0,1,high|group(4,r))
    add(1,3,high|group(1,r));add(1,2,high|group(3,r))
    add(2,4,high|group(2,r)|group(3,r))
    assert all(len(t)<=N*r for t in out)
    return out
def raw(t,x):
    return any(x>>p&1 and not x&neg for p,neg in t)
def answer(T,x):return mask(i for i,t in enumerate(T) if raw(t,x))
def specified(x,r):
    if not x:return 0
    j=(x.bit_length()+r-1)//r
    if j>=5:return j
    a,b,c,d=[int(bool(group(i,r)&x)) for i in range(1,5)]
    return ((3,1,3,1,3,1,3,1) if c else (0,1,2,3,4,4,2,2))[a+2*b+4*d]
def check_family(q,r):
    T=terms(q,r);g=r*((1<<q)-1);k=(1<<(r+1))-2
    # All low inputs, and all high inputs covered by a highest-hit case split.
    xs=list(range(1<<(4*r)))
    if g<=14:xs=list(range(1<<g))
    else:
        xs+=[(1<<p)|z for p in range(4*r,g) for z in (0,(1<<p)-1)]
    seen={}
    for x in xs:
        c=answer(T,x)
        assert c==specified(x,r)
        if c==0:assert not x;continue
        D=group(c,r) if c!=3 else group(1,r)|group(3,r)
        assert D&x
        seen.setdefault(c,set()).add(x&D)
    assert max(map(len,seen.values()))<=k
    # One essential-input witness for each claimed entry, and a syntactic
    # nonappearance certificate for each claimed absent entry.
    supports=[]
    for t in T:
        support=union((1<<p)|neg for p,neg in t)
        for i in bits(support):
            assert any(raw(t,x)!=raw(t,x^(1<<i)) for x in xs)
        supports.append(support)
    A=[r*((1<<q)-(1<<j)) for j in reversed(range(q))]
    b=sorted(s.bit_count() for s in supports)
    assert b==A[:-3]+[g-r]*3
    assert sum(b)-sum(A)==r and sum(abs(x-y) for x,y in zip(b,A))==3*r
    print('witness q,r',q,r,'cases',len(xs),'sizes',b,'cost',sum(b))
    return supports

def audit_matrix(q):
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
    for t in terms(q,1):
        checks=[union(atoms[2*j] for j,(p,N) in enumerate(t)
                      if not ((i==p and b==1) or ((N>>i)&1 and b==0)))
                for i in range(n) for b in (0,1)]
        assert mask(i for i in range(n) if checks[2*i]!=checks[2*i+1])==union((1<<p)|N for p,N in t)
        targets=[R[g]|(1<<n)]*n+[R[g]]*n+checks
        fixed=cover(targets,base)
        samples=range(1<<g) if g<=7 else [0]+[1<<i for i in range(g)]+[(1<<i)|(1<<j) for i,j in combinations(range(g),2)]
        for x in samples:
            A=(1<<n)-1|mask(2*n+2*i+(1-(x>>i&1)) for i in range(n))
            extra=cover(targets,[A])
            result=all(a|b==v for a,b,v in zip(fixed,extra,targets))
            assert result==raw(t,x)
            count+=1
    print('literal matrix tests g',g,'answers',count)

def degree_checks():
    cases=0
    for q in range(2,12):
        def visit(i,last,margin,pos,neg):
            nonlocal cases
            if i==q:
                assert pos>=2*neg
                cases+=1;return
            b=q-i-1
            for d in range(min(last,b+margin)+1):
                t=(1<<b)-(1<<d)
                visit(i+1,d,margin+b-d,pos+max(0,t),neg+max(0,-t))
        visit(0,q-1,0,0,0)
    print('prefix-compatible degree lists q=2..11:',cases)

def profile_distance(rows):
    # q=3, r=1. All chains of omitted sets of sizes 3,1,0; allow any row order.
    full=127;U=[full^s for s in rows]
    pairs=[]
    for I in combinations(range(7),3):
        for j in I:
            chain=[mask(I),1<<j,0]
            for h in permutations(U):
                errors=[(a^b).bit_count() for a,b in zip(h,chain)]
                pairs.append((sum(errors),max(errors)))
    return min(v for v,t in pairs),min(t for v,t in pairs)
def selector_audit():
    # For q=3 force one omitted variable per bit. Each 3-cube parallel to the
    # omitted variables can be solved independently. Legal answers for code 3
    # use x1 XOR x3, all other codes c>0 require xc=1.
    omitted=[1,3,0]  # zero based
    outside=sorted(set(range(7))-set(omitted))
    cube=[mask(omitted[i] for i in bits(j)) for j in range(8)]
    ways=[]
    for seed in range(16):
        s=mask(outside[i] for i in bits(seed))
        opts=[]
        for a in cube:
            x=s|a
            y=x^(4 if x&1 else 0)
            opts.append([i+1 for i in bits(y)] or [0])
        out=[0]*8
        def count(i):
            if i==8:return 1
            ans=0
            for val in opts[i]:
                if all(not ((val^out[i^(1<<j)])>>j&1) for j in bits(i)):
                    out[i]=val;ans+=count(i+1)
            return ans
        ways.append(count(0))
    assert all(ways)
    print('independent 3-cube completion count per slice',ways)
def perturbations():
    for j in [1,8]:
        N=31
        def f(x):return j if x.bit_length()==16+j and x>>(j-1)&1 else x.bit_length()
        rows=[]
        for b in range(5):
            s=mask(i for i in range(N) if any((f(x)^f(x^(1<<i)))>>b&1
                        for x in [0]+[1<<k for k in range(N)]))
            rows.append(s)
        assert sorted(a.bit_count() for a in rows)==[17,24,28,30,31]
        nested=all(a&b in (a,b) for a,b in combinations(rows,2))
        assert nested==(j==8)
        print('override',16+j,'->',j,'nested',nested)
if __name__=='__main__':
    degree_checks()
    rows=check_family(3,1)
    assert profile_distance(rows)==(3,2)
    print('distance to optimal chains q=3: total 3, maximum 2')
    for q,r in [(3,2),(4,1),(5,1),(5,2)]:check_family(q,r)
    selector_audit();perturbations()
    audit_matrix(3);audit_matrix(5)
    print('PASS')
