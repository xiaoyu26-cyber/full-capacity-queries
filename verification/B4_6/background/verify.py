"""B4.5. Run with CPython 3.10+, no dependencies or -O.
Ground truth for n<=3 uses literal left sets, matrix membership, reachable output
states and support covers. The SCC and deletion formulas are evaluated separately.
"""
from itertools import product
from functools import cache, reduce
from operator import or_

if not __debug__:raise SystemExit("Run without -O")
def union(sets):return reduce(or_,sets,0)
def subset(x,y):return not x&~y
def bits(x):
    while x:
        bit=x&-x
        yield bit.bit_length()-1
        x^=bit
def subs(x):
    y=x
    while True:
        yield y
        if not y:break
        y=(y-1)&x
def graphs(n):
    possible=[(i,j) for i in range(n) for j in range(n) if i!=j]
    for mask in range(1<<len(possible)):yield [possible[i] for i in bits(mask)]
def components(n,edges,active):
    reach=[1<<i for i in range(n)]
    for i,j in edges:reach[i]|=1<<j
    for k in bits(active):
        for i in bits(active):
            if reach[i]>>k&1:reach[i]|=reach[k]
    while active:
        i=next(bits(active))
        block=union(1<<j for j in bits(reach[i]&active) if reach[j]>>i&1)
        yield block
        active^=block
def by_graph(n,edges,H):
    common=(H&-H).bit_length()-1
    live=union(s^common for s in bits(H))
    return max((len({s&D for s in bits(H)}) for D in components(n,edges,live)),default=1)
def delete(n,edges,b):
    return min(n-A.bit_count() for A in range(1<<n)
               if all(D.bit_count()<=b for D in components(n,edges,A)))
def closure(g):
    S={0}
    for a in g:S|={s|a for s in S}
    return S

def explicit(n,edges):
    # row blocks: ordinary markers, then edge markers, private indices and tags
    l=n+len(edges);U=(1<<l)-1;F=((1<<(2*n))-1)<<l
    W=[(1<<i)|union(1<<(n+h) for h,(j,k) in enumerate(edges) if k==i) for i in range(n)]
    spill=[union(1<<(n+h) for h,(j,k) in enumerate(edges) if j==i) for i in range(n)]
    a=[W[i]|(1<<(l+2*i+b))|(spill[i] if b==0 else 0) for i in range(n) for b in (0,1)]
    R=[(U^W[i])|F|(1<<(l+2*n+i)) for i in range(n)]
    S=closure(a+R)
    maxk=0
    for r in S:
        mins={}
        for p in sorted(S):
            L=mins.setdefault(r|p,[])
            if not any(subset(t,p) for t in L):L.append(p)
            maxk=max(maxk,len(L))
    assert maxk==2
    guard=[union(v for j,v in enumerate(a) if j!=(h^1)) for h in range(2*n)]
    J=(1<<n)-1
    base=[(1<<i)|(1<<(n+i)) for i in range(n)]+[1<<(2*n+j) for j in range(2*n)]
    M=[x|U for x in R]+R+guard
    def feasible(cols,A):
        cover=[0]*(4*n)
        for p,t in product(a+R,base+[A]):
            if all(subset(p,cols[j]) for j in bits(t)):
                for j in bits(t):cover[j]|=p
        return cover==cols
    states=[]
    for s in range(1<<n):
        selected=[2*i+(s>>i&1) for i in range(n)]
        A=J|union(1<<(2*n+j) for j in selected)
        assert feasible(M,A)
        for i in range(n):
            t=J|union(1<<(2*n+j) for j in range(2*n) if j!=2*i+1)
            assert feasible([a[0] if t>>j&1 else 0 for j in range(4*n)],A)==(not s>>i&1)
        allowed={p for p in S if all(subset(p,guard[j]) for j in selected)}
        assert allowed==closure(a[j] for j in selected)
        states.append({p:p&U for p in allowed})
    return U,states

def actual(H,U,states):
    # For every pair of common states solve exact set cover, then minimise
    # the peak along increasing paths. Fixed guards allow serialising unions.
    common=set.intersection(*(set(states[s].values()) for s in bits(H)))
    best={0:0}
    for x in sorted(common):
        if x==U:return best[x]
        transitions={}
        for s in bits(H):
            for p,t in states[s].items():
                y=x|t
                if x==y or y not in common:continue
                L=transitions.setdefault(y,{})
                L[p]=L.get(p,0)|(1<<s)
        for y,available in transitions.items():
            masks=set(available.values())
            @cache
            def cover(h):
                if not h:return 0
                return 1+min(cover(h&~a) for a in masks if a&h&-h)
            best[y]=min(best.get(y,1<<20),max(best[x],cover(H)))
    raise AssertionError("unreachable")

def optimal(costs,b):
    # All possible binary questions, including ones no matrix may realise.
    @cache
    def solve(H):
        if costs[H]<=1<<b:return 0
        return 1+min(max(solve(A),solve(H^A)) for A in subs(H)
                     if A and A<(H^A))
    return solve(len(costs)-1)
def exhaustive(n):
    num=leaves=trees=0
    for e in graphs(n):
        num+=1
        U,states=explicit(n,e)
        costs=[0]
        for H in range(1,1<<(1<<n)):
            t=actual(H,U,states)
            assert t==by_graph(n,e,H),(n,e,H,t)
            costs.append(t);leaves+=1
        for b in range(n+1):
            assert optimal(costs,b)==delete(n,e,b)
            trees+=1
    print('n',n,'graphs',num,'candidate families',leaves,'decision problems',trees)
def path(n):
    e=[(i,j) for i in range(n) for j in range(n) if abs(i-j)==1]
    Q=[delete(n,e,b) for b in range(n+1)]
    assert Q==[n//(b+1) for b in range(n+1)]
    costs=[1<<min(b for b,q in enumerate(Q) if q<=t) for t in range(n+1)]
    print('bidirected path',n,'queries 0..n, optimal peaks',costs)
if __name__=='__main__':
    for n in (1,2,3):exhaustive(n)
    for n in (5,7,10):path(n)
    print('PASS')

def capacity7():
    # Exact upper envelope of leaf sizes with a given set of known coordinates.
    n=7
    e=[(i,j) for i in range(n) for j in range(n) if abs(i-j)==1]
    from math import prod
    for K in (3,4,7,8):
        candidates={}
        for f in range(128):
            lens=[D.bit_count() for D in components(n,e,127^f)]
            candidates[f]=prod(min(K,1<<length) for length in lens)
        bound=max(candidates.values())
        indices=[list(i+1 for i in bits(f)) for f,v in candidates.items() if v==bound]
        print('path 7, cap',K,'leaf bound',bound,'maximisers',indices)
        if K==3:assert bound<32
        if K==7:assert bound<64
        if K==8:assert bound==64 and indices==[[4]]
    # Enumerate all maximal proper boxes by their omitted row and column.
    boxes=[union(1<<(r*8+c) for r in range(8) for c in range(8)
                 if r!=row and c!=col) for row in range(8) for col in range(8)]
    assert max((a|b).bit_count() for a,b in product(boxes,repeat=2))==62
    print('path 7 checks PASS')
if __name__=='__main__':capacity7()
