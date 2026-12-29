"""Independent checks of B4.6, Python 3.10+. Use python -B verify.py."""
from background.verify import union,bits,subs,subset,closure,actual
from itertools import product,combinations
from functools import cache
if not __debug__:raise SystemExit("Disable -O")

class Instance:
    def __init__(self,n,markers):
        # markers: (target vertex, source subset bitmask)
        self.n=n
        self.V=(1<<n)-1
        self.markers=markers
        l=n+len(markers)
        self.U=(1<<l)-1
        F=self.V|(self.V<<n)
        F<<=l
        W=[(1<<i)|union(1<<(n+h) for h,(j,P) in enumerate(markers) if j==i) for i in range(n)]
        spill=[union(1<<(n+h) for h,(j,P) in enumerate(markers) if P>>i&1) for i in range(n)]
        self.a=[W[i]|(1<<(l+2*i+b))|(spill[i] if b==0 else 0) for i in range(n) for b in (0,1)]
        self.R=[(self.U^W[i])|F|(1<<(l+2*n+i)) for i in range(n)]
        self.B=[(1<<i)|(1<<(n+i)) for i in range(n)]+[1<<(2*n+j) for j in range(2*n)]
        self.guards=[union(v for j,v in enumerate(self.a) if j!=(h^1)) for h in range(2*n)]
    def indices(self,s):return [2*i+(s>>i&1) for i in range(self.n)]
    def direct(self,cols,s):
        # Union all original rectangles contained in the requested matrix.
        A=self.V|union(1<<(2*self.n+j) for j in self.indices(s))
        out=[0]*len(cols)
        for t in self.B+[A]:
            js=list(bits(t))
            allowed=self.U|union(self.R)
            for j in js:allowed &= cols[j]
            v=union(p for p in self.a+self.R if subset(p,allowed))
            for j in js:out[j]|=v
        return out==cols
    def states(self):
        S=closure(self.a+self.R)
        table=[]
        for s in range(1<<self.n):
            js=self.indices(s)
            usable={p for p in S if all(subset(p,self.guards[j]) for j in js)}
            assert usable==closure(self.a[j] for j in js)
            table.append({p:p&self.U for p in usable})
        return table

def cost(n,markers,H,check=False):
    V=(1<<n)-1
    def valid(I):
        return all((I>>j&1) or len({bool(P&I&~s) for s in H})==1 for j,P in markers)
    def weight(D):return len({s&D for s in H})
    family=[I for I in range(V+1) if valid(I)]
    bound=max(min(weight(I&B) for I in family if I&B) for B in range(1,V+1))
    if check:
        # Try every feasible first choice which is within the threshold.
        @cache
        def walk(I):
            if I==V:return True
            nxt=[J for J in family if J!=I and subset(I,J) and weight(J^I)<=bound]
            return bool(nxt) and all(walk(J) for J in nxt)
        assert walk(0)
        # Compression of equal/complementary columns and greatest feasible subset.
        classes={}
        fixed=0
        for i in range(n):
            key=tuple(((s^H[0])>>i)&1 for s in H)
            if any(key):classes[key]=classes.get(key,0)|(1<<i)
            else:fixed|=1<<i
        def shrink(X):
            while True:
                old=X
                for j,P in markers:
                    if X>>j&1:continue
                    if any(not(P&X&~s) for s in H):
                        X &= ~union(P&~s for s in H)
                if X==old:return X
        for X in range(1<<n):
            assert shrink(X)==union(I for I in family if subset(I,X))
        X=fixed
        while X!=V:
            old=X
            for block in classes.values():X=shrink(X|block)
            if old==X:break
        assert (X==V)==(bound<=2)
    return bound

def small():
    # For each target with two in-neighbours they may be separate or merged.
    graphs=families=0
    for n in (1,2,3):
        V=(1<<n)-1
        menus=[]
        for j in range(n):
            src=V^(1<<j)
            opts=[[(j,1<<i) for i in bits(P)] for P in subs(src)]
            if n==3:opts.append([(j,src)])
            menus.append(opts)
        for choice in product(*menus):
            graphs+=1
            markers=sum(choice,[])
            m=Instance(n,markers)
            states=m.states()
            for h in range(1,1<<(1<<n)):
                H=list(bits(h))
                assert actual(h,m.U,states)==cost(n,markers,H,True)
                families+=1
    print('marker systems',graphs,'nonempty candidate families',families)
    old=Instance(3,[(2,3),(0,4),(1,4)])
    H=[s for s in range(8) if s&3!=3]
    assert actual(union(1<<s for s in H),old.U,old.states())==3
    print('B4.5 six-candidate example: exact peak 3')

def matrix_checks(g,h):
    n=g+h
    markers=[(j,(1<<g)-1) for j in range(g,n)]+[(j,1<<i) for j in range(g) for i in range(g,n)]
    m=Instance(n,markers)
    R=m.R[g]
    T=R|(1<<n)
    def test(conditions):
        # source i contributes its 0-block if all literal requirements hold.
        check=[union(m.a[2*i] for i,req in conditions.items() if req.get(j,b)==b)
               for j in range(n) for b in (0,1)]
        cols=[T]*n+[R]*n+check
        for s in range(1<<n):
            answer=any(all((s>>i&1)==v for i,v in req.items()) for req in conditions.values())
            assert m.direct(cols,s)==answer
        return 1<<n
    calls=0
    for P in range(1<<g):calls+=test({i:{i:0} for i in bits(P)})
    for r in range(1,g+1):
        groups=(g+r-1)//r
        for bit in range(groups.bit_length()):
            cond={}
            for i in range(g):
                if (1+i//r)>>bit&1:
                    cond[i]={j:1 for j in range((i//r)*r)}
                    cond[i][i]=0
            calls+=test(cond)
    print('matrix tests g,h',g,h,'answers',calls)
    return calls

def batched(g):
    # Positive answer on any member of a chosen source group. A leaf is valid
    # if all empty or if one subset is guaranteed to hit and costs <=K.
    V=(1<<g)-1
    @cache
    def leaf(h):
        if h==1:return 2
        return min((len({s&D for s in bits(h)}) for D in range(1,V+1)
                    if all(s&D for s in bits(h))),default=10**6)
    tests=[union(1<<s for s in range(V+1) if s&P) for P in range(1,V+1)]
    @cache
    def possibilities(h,q):
        # remove duplicate partitions and nested redundant test lists
        questions=set(t&h for t in tests)-{0,h}
        out=set()
        for comb in combinations(questions,min(len(questions),q)):
            part={h}
            for t in comb:part={z for p in part for z in (p&t,p&~t) if z}
            out.add(tuple(sorted(part)))
        return out
    @cache
    def minimax(h,qs):
        if not qs:return leaf(h)
        return min(max(minimax(k,qs[1:]) for k in part)
                   for part in possibilities(h,qs[0]))
    from math import prod
    runs=0
    for qs in [(1,),(2,),(3,),(1,1),(1,2),(2,1),(1,1,1)]:
        b=prod(q+1 for q in qs)-1
        value=minimax((1<<(V+1))-1,qs)
        assert value==max(2,(1<<((g+b-1)//b))-1),(g,qs,value)
        runs+=1
    print('OR batch minimax g',g,'schedules',runs)
if __name__=='__main__':
    small()
    print('matrix answers total',sum(matrix_checks(g,h) for g,h in [(2,4),(3,6),(4,2)]))
    for g in (2,3,4):batched(g)
    print('PASS')
