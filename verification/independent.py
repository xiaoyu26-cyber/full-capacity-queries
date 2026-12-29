"""Independent checks for the full-capacity preprint (Python 3.10+, standard library).

No archived program is imported. The sole data input is the rational multiplier
list. All other objects are reconstructed here. These are checks of particular
examples, finite regimes and implication certificates, not a formal proof of
the structural reductions.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
import json
from pathlib import Path


def require(test, reason):
    if not test:
        raise ValueError(reason)


def no_duplicates(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON key")
    return obj


def certificate_rows(x):
    """Numerical slacks (nonnegative convention), evaluated on a test vector.

    The input coordinates are s,t,c,D,d_s,d_t,d_c,E,B,Gamma,w. Here w is
    A in the general estimate, r in the seven-row estimate. Rows 0..23
    are available to every certificate. The remaining row order follows the
    archived weights.json. Each returned target must equal a nonnegative
    combination of its slacks on the whole eleven-dimensional space.
    """
    s,t,c,D,ds,dt,dc,E,B,G,w = x
    L = s + t + c
    q = (dt + dc - D, ds + dc - D, ds + dt - D)
    fixed = [s,t-s,c-t,L-D,E,B-c,B+s-D,w,G]
    for slack, d, overlap in zip((s,t,c),(ds,dt,dc),q):
        fixed.extend([d,D-d,L-slack-d,slack+d-D,overlap])
    # Values of Gamma bounded by each expression in the list.
    def limits(*bounds):
        return [b-G for b in bounds]
    yield "small_gap", fixed+limits(w/8), 2*(w+L)-13*G
    yield "dominant_E0", fixed+[c-w/8]+limits(w/4-B), w+L-7*G
    yield "dominant_positive", fixed+limits(w/2-B,w/4+E-B)+[D-w/4-E], w+L-7*G
    yield "other_table", fixed+limits(3*w/16-c,w/16+s+t-c), w-8*G
    yield "cycle_max_d", fixed+limits(dc+w/8+E-L)+[w/8-E,c-w/8], w-8*G
    row = fixed+[c-2*w]+limits(4*w-B,w+E-B)+[D-4*w-E]
    yield "seven_dom_gap", row, w-2*G
    yield "seven_dom_cost", row, L-9*w-3*G
    for k in range(1,4):
        for active in combinations(range(3),k):
            tag = str(sum(2**i for i in active))
            def projection(theta):
                pos = [q[i]-theta if i in active else theta-q[i] for i in range(3)]
                return [D-theta-E]+pos+[sum(q[i] for i in active)-k*theta-E]
            row = fixed+projection(w/4)+[c-w/8,w/8-E]+limits(3*w/8+E-B,w/2+2*E-L)
            yield "cycle_"+tag, row, 2*(9*w/8+L)-13*G
            row = fixed+projection(4*w)+[c-2*w,w-E]+limits(4*w-B,3*w+E-B,5*w+2*E-L)
            yield "seven_gap_"+tag, row, w-2*G
            yield "seven_cost_"+tag, row, L-5*w-3*G


def rational():
    path = Path(__file__).resolve().parent / "B4_13" / "weights.json"
    obj = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicates)
    # Equality on all basis vectors suffices by linearity, independent
    # of whether a basis vector is feasible for the inequalities.
    for j in range(11):
        vector = [Fraction(int(i == j)) for i in range(11)]
        names = set()
        for key, rows, goal in certificate_rows(vector):
            require(key not in names, "duplicate certificate")
            names.add(key)
            value = 0
            for index, weight in obj[key].items():
                n = int(index)
                require(str(n)==index and 0<=n<len(rows), "invalid multiplier index")
                require(type(weight) is str, "use exact rational strings")
                factor = Fraction(weight)
                require(factor >= 0, "negative multiplier")
                value += factor * rows[n]
            require(value == goal, (key,j,value,goal))
        require(set(obj)==names and len(names)==28, "certificate coverage")
    print("Exact identities:",len(names),"certificates on",11,"basis vectors each")


def degree_profiles():
    # Independent dynamic program over prefix length, last outdegree and
    # used degree sum. Optimize the convex sum over the full prefix relaxation.
    profile_counts = []
    for n in range(3,21):
        @lru_cache(None)
        def best(i, last, used):
            if i==n:
                return 1,0
            cap=(i+1)*(2*n-2-i)//2-used
            count=maximum=0
            for a in range(min(last,cap)+1):
                ways,bound=best(i+1,a,used+a)
                count+=ways
                maximum=max(maximum,2**a-1+bound)
            return count,maximum
        count=0
        A=2**(n-3)
        for x in range(n-1):
            for y in range(x+1):
                ways,tail=best(2,min(y,n-3),x+y)
                count+=ways
                loss=2**n-1-n-(2**x-1)-(2**y-1)-tail
                if n <= 5:
                    require(tail<=loss and tail+2**y-1<=loss+2*A,(n,x,y))
                if n >= 4:
                    # Six rows of the degree-deficit table (units A/4).
                    p=min(n-2-x,2)
                    q=min(n-2-y,2)
                    bound={(0,0):6,(0,1):9,(0,2):12,(1,1):11,(1,2):15,(2,2):16}[p,q]
                    require(4*loss>=bound*A,(n,x,y,loss))
                    if (p,q)!=(0,0):
                        require(2*(8*A-2**x-2*loss) <= 3*A,(n,x,y))
                        require(2*(8*A-2**x-2**y-2*loss) <= A,(n,x,y))
        profile_counts.append(count)
    require(sum(profile_counts[1:10])==535728,"degree profile total")
    print("Nontriangle degree profiles n=3..20:",profile_counts)


def four():
    # Coefficients of product_{i<j}(1+x_i+x_j) count labelled oriented
    # graphs by score vector. Each missing edge contributes the constant.
    poly=Counter({(0,0,0,0):1})
    for i,j in combinations(range(4),2):
        nxt=poly.copy()
        for key,val in poly.items():
            for a in (i,j):
                d=list(key)
                d[a]+=1
                nxt[tuple(d)]+=val
        poly=nxt
    counts=Counter()
    for scores, mult in poly.items():
        a,b,c,d=sorted(scores,reverse=True)
        u,v,w,z=(2**t-1 for t in (a,b,c,d))
        gap=11-(u+v+w+z)
        if a==3:
            require(max(z,w+z-1,v+w+z-4)<=gap,scores)
            counts["leader"]+=mult
        elif c==2:
            require((a,b,c,d)==(2,2,2,0) and gap==2,scores)
            counts["cycle"]+=mult
        else:
            require((b==2 and gap>=3 and w+z<=2 and v+w+z<=5) or
                    (b<2 and gap>=5 and v+w+z<=3),scores)
            counts["other"]+=mult
    require(counts=={"leader":108,"cycle":8,"other":613},counts)
    print("Four-tail graph counts:",dict(counts))


def seven_scalar():
    # Search directly for violations. For a proposed positive gap g, the
    # least possible E is max(1,g+c-3r,ceil((g+L-5r)/2)). Feasibility
    # decreases with g, so test only the first gap violating each bound.
    profiles=0
    for r in range(1,25):
        for s,t,c in combinations_with_replacement(range(r+1,4*r),3):
            if c<2*r:
                continue
            L=s+t+c
            # Dominant case. Lower bound on a violating positive gap.
            g=max(1,min(r//2,(L-7*r)//3)+1)
            require(g>4*r-c or g>s-3*r,(s,t,c,r,"dominant"))
            if L>=7*r:
                continue
            # The three sign-count cases impose a*E<=b.
            for a,b,cap in ((2,L+c-8*r,r//2),
                            (3,3*L-s-16*r,r//4),
                            (1,L-6*r,0)):
                if b<a:
                    continue
                profiles+=1
                g=max(1,min(cap,(L-5*r)//3)+1)
                e=max(1,g+c-3*r,(g+L-5*r+1)//2)
                require(g>4*r-c or g>s-r or e>r or a*e>b,(s,t,c,r,a,b))
    require(profiles==280176,"positive-error profile count")
    print("Seven-row scalar profiles with positive error bound:",profiles)


def repair():
    # Collapse the tail to a multiplicity profile. Optimize the joint
    # decision of retaining or discarding each P-only cell and each tail
    # column outside P by saved weight (2 for membership in P to allow
    # one extra payment in row two, plus all tail occurrences).
    checks=0
    for m in range(1,9):
        for p in range(m+1):
            for nm in combinations_with_replacement(range(5),m-p):
                outside=sum(a>0 for a in nm)
                repeated=sum(a>1 for a in nm)
                for overlap in range(p+1):
                    union=outside+overlap
                    for w in range(max(p,union),m+1):
                        free=w-p
                        z=max(0,outside-free)
                        b=max(0,repeated-free)
                        # P cells in the tail occupy slots even when omitted
                        # from the third row, so never remove them.
                        removable=sorted([2]*(p-overlap)+[a for a in nm if a])
                        require(sum(removable[:z])<=z+b and z<=len(removable),(m,p,nm))
                        require(z-b<=nm.count(1) and b<=p-overlap,(w,p,nm))
                        checks+=1
    print("Repair multiplicity checks (1..8 columns, 0..4 occurrences):",checks)


def answer(x,n,mode):
    def hit(j):
        return (x>>(j-1))&1
    def flag(j):
        if n==7:
            return hit(j)
        return hit(2*j)|hit(2*j+1)
    k=max((j for j in (5,6,7) if flag(j)),default=0)
    if not k:
        a,b,c,d=map(flag,(1,2,3,4))
        k=(c or a and not d)+2*(c and not a or not c and b)+4*(not c and not b and d)
    if n==7:
        return k
    if mode=="A" and k==4 and hit(1):
        return 1
    if mode=="B" and k==5 and hit(3):
        return 3
    low=hit(3)|hit(7) if k==3 else hit(2*k+1)
    return 2*k+low


def examples():
    # Minimize lost old cells directly using suffix-union feasibility,
    # without DP over heights or the archived assignment solver.
    for n,mode in [(7,"seven"),(15,"A"),(15,"B")]:
        bits=range(n.bit_length())
        table=[answer(x,n,mode) for x in range(2**n)]
        require(set(table)==set(range(n+1)),mode)
        for x,v in enumerate(table):
            pair=(v==3 if n==7 else v in (6,7))
            witness=(1<<(v-1)) if v else 0
            if pair:
                witness|=witness>>(2 if n==7 else 4)
            require((x&witness).bit_count()==1 if v else x==0,(mode,x,v))
        ignores=[]
        for bit in bits:
            ignores.append(frozenset(j+1 for j in range(n) if all(
                ((table[x]^table[x^(1<<j)])>>bit)&1==0 for x in range(2**n) if not (x>>j)&1)))
        ideals=tuple(2**j-1 for j in reversed(bits))
        size=sum(abs(a-b) for a,b in zip(ideals,sorted(map(len,ignores),reverse=True)))
        excess=sum(ideals)-sum(map(len,ignores))
        losses=[]
        for rows in permutations(ignores):
            cells=[(i,j) for i,row in enumerate(rows) for j in row]
            for k in range(len(cells)+1):
                if any(all(len({j for i,j in keep if i>=h})<=cap
                           for h,cap in enumerate(ideals))
                       for keep in combinations(cells,len(cells)-k)):
                    losses.append(k)
                    break
        d1=excess+2*min(losses)
        require((excess,size,d1)=={"seven":(1,3,3),"A":(3,5,7),"B":(3,5,5)}[mode],mode)
        print(mode,"inputs",len(table),"ignored (low bit first)",list(map(sorted,ignores)),
              "Delta, size, D1",(excess,size,d1))


if __name__=="__main__":
    rational()
    degree_profiles()
    four()
    seven_scalar()
    repair()
    examples()
    print("PASS")
