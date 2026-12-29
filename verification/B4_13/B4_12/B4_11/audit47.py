"""Finite audits for B.4.7. Run with Python 3.10+, no packages or -O."""
from collections import Counter
from itertools import product, combinations, permutations
from functools import cache
from math import factorial
if not __debug__:raise SystemExit('Assertions must be enabled')

def schedules(q):
    if not q:
        yield ()
    for b in range(1,q+1):
        for tail in schedules(q-b):
            yield (b,)+tail

def widths(schedule,r=1):
    return [[r*((1<<b)-(1<<j))*(1<<sum(schedule[i+1:])) for j in reversed(range(b))]
            for i,b in enumerate(schedule)]
def total(s,r=1):
    return sum(map(sum,widths(s,r)))
def plans():
    for k in range(1,6):
        print('rounds',k,sorted((total(s),s) for s in schedules(5) if len(s)==k))

def small():
    # Each pair of functions on 3 source bits is permitted, independent of what
    # matrices can express. On a nonempty cell, allow either a known hit or
    # two complementary coordinates. Do not assume a priority selector.
    def ok(H):
        if not H or H=={0}:return True
        for D in range(1,8):
            image={x&D for x in H}
            if 0 not in image and len(image)<=2:return True
        return False
    def depends(f,domain):
        return {i for i in range(3) if any(x^(1<<i) in domain and
            ((f>>x)^(f>>(x^(1<<i))))&1 for x in domain)}
    tables=[{x for x in range(8) if f>>x&1} for f in range(256)]
    V=set(range(8))
    deps=[depends(f,V) for f in range(256)]
    count=Counter()
    for f,A in enumerate(tables):
        for g,B in enumerate(tables):
            if all(ok(t) for t in [A&B,A-B,B-A,V-(A|B)]):
                d=len(deps[f])+len(deps[g])
                if d==5:assert deps[f]<=deps[g] or deps[g]<=deps[f]
                count[d]+=1
    assert min(count)==5
    print('3 sources all 65536 ordered pairs of truth tables; feasible by total dependence',dict(sorted(count.items())))

def selectors():
    n=7
    incidence=Counter()
    # All 7! assignments for a fixed first-hit rule; compute actual essential inputs.
    for labels in permutations(range(1,8)):
        # position i of priority list affects bit b iff a label at i or later has b set
        seen=0
        weight=0
        for code in reversed(labels):
            seen|=code
            weight+=seen.bit_count()
        incidence[weight]+=1
    assert min(incidence)==17 and max(incidence)==21
    print('7-source priority code assignments',dict(sorted(incidence.items())))

def matrix(g,r):
    # Literal union of generating rectangles, with all 2g receiver coordinates.
    # Cache row subsets in the direct check. All receivers have identical guard
    # choices for both answers, so fixing them is exact here.
    h=2*g;n=g+h
    markers=[(j,(1<<g)-1) for j in range(g,n)]+[(j,1<<i) for j in range(g) for i in range(g,n)]
    l=n+len(markers)
    U=(1<<l)-1;F=((1<<(2*n))-1)<<l
    W=[(1<<i)|sum(1<<(n+t) for t,(j,P) in enumerate(markers) if j==i) for i in range(n)]
    spill=[sum(1<<(n+t) for t,(j,P) in enumerate(markers) if P>>i&1) for i in range(n)]
    a=[W[i]|(1<<(l+2*i+b))|(spill[i] if b==0 else 0) for i in range(n) for b in (0,1)]
    R=[(U^W[i])|F|(1<<(l+2*n+i)) for i in range(n)]
    J=(1<<n)-1
    base=[(1<<i)|(1<<(n+i)) for i in range(n)]+[1<<(2*n+j) for j in range(2*n)]
    @cache
    def inside(rows):
        z=0
        for v in a+R:
            if v&rows==v:z|=v
        return z
    def rectangles(cols,rights):
        out=[0]*(4*n)
        for t in rights:
            idx=[j for j in range(len(cols)) if t>>j&1]
            meet=-1
            for j in idx:meet &= cols[j]
            v=inside(meet)
            for j in idx:out[j]|=v
        return out
    q=(g//r).bit_length()
    assert g==r*((1<<q)-1)
    checked=[]
    @cache
    def probe(first,last,b):
        # Pick the earliest active block inside [first,last), encode with
        # descending codes. A zero last code can be omitted entirely.
        tests={}
        for i in range(first,last):
            code=(g-1-i)//r+1
            if (code>>b)&1:
                tests[i]={j:1 for j in range(first,(i//r)*r)}
                tests[i][i]=0
        G=[]
        for j in range(n):
            for val in (0,1):
                mask=0
                for i,t in tests.items():
                    if t.get(j,val)==val:mask|=a[2*i]
                G.append(mask)
        # Compare actual differing source columns to the priority windows.
        # A prefix with no zero-code has a power-of-two number of groups.
        countgroups=(last-first)//r
        width=countgroups+int(last==g)
        expected={i for i in range(first,last) if ((g-1-i)//r+1)%width >= (1<<b)}
        observed={i for i in range(g) if G[2*i]!=G[2*i+1]}
        assert expected==observed
        checked.append(len(observed))
        assert all(G[2*i]==G[2*i+1] for i in range(g,n))
        cols=[R[g]|(1<<n)]*n+[R[g]]*n+G
        fixed=rectangles(cols,base)
        table=[]
        for x in range(1<<g):
            A=J|sum(1<<(2*n+2*i+(1-((x>>i)&1))) for i in range(n))
            extra=rectangles(cols,[A])
            table.append(int(all(p|s==z for p,s,z in zip(fixed,extra,cols))))
        return table
    def index(x):
        return 0 if not x else ((1<<q)-1)-(((x&-x).bit_length()-1)//r)
    count=0
    for sched in schedules(q):
        bins={0:set(range(1<<g))};t=q
        for stage,p in enumerate(sched):
            nxt={}
            for prefix,domain in bins.items():
                groupids=[z for z in range(1,1<<q) if z>>t==prefix]
                first=g-r*max(groupids)
                last=g-r*(min(groupids)-1)
                for b in reversed(range(t-p,t)):
                    f=probe(first,last,b)
                    count+=len(domain)
                    for x in domain:
                        assert f[x]==((index(x)>>b)&1)
                    if prefix==0:
                        essential=sum(any(x^(1<<i) in domain and f[x]!=f[x^(1<<i)]
                                          for x in domain) for i in range(g))
                        assert essential==r*((1<<t)-(1<<b))
                for x in domain:nxt.setdefault(index(x)>>(t-p),set()).add(x)
            bins=nxt;t-=p
        assert len(bins)==1<<q
    print('source column sets checked',len(checked))
    print('literal matrix probes g,r',g,r,'branch answers',count)

def tournaments():
    for n in range(1,6):
        pairs=list(combinations(range(n),2))
        best=0;winners=0
        for signs in product(range(3),repeat=len(pairs)):
            d=[0]*n
            for (i,j),s in zip(pairs,signs):
                if s:d[i if s==1 else j]+=1
            v=sum((1<<a)-1 for a in d)
            if v>best:best=v;winners=0
            if v==best:winners+=1
        assert best==(1<<n)-1-n and winners==factorial(n)
        print('batch',n,'oriented graphs',3**len(pairs),'tight graphs',winners)

if __name__=='__main__':
    plans()
    small()
    selectors()
    tournaments()
    for g,r in [(3,1),(6,2),(7,1)]:matrix(g,r)
    print('PASS')
