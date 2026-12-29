"""Structure First B.4.10, Python >=3.10. Use python -B verify.py."""
from itertools import permutations, product
from functools import lru_cache
from background.cross import terms as old_terms, pos, distance, oracle as old_oracle
if not __debug__:
    raise SystemExit("run without -O")

# The unmodified two-member-pair selector in B.4.9. Expand into conditions
# on 15 group flags and, where needed, two marked subgroups.
def dnf():
    rows = old_terms('base')
    # Make enhanced mask P or Q a separate positive literal in positions 16,17.
    P,Q=pos(16),pos(17)
    row = []
    for x,y in rows[2]:
        if x in (pos(8),pos(9)): y |= P
        if x in (pos(10),pos(11)): y |= Q
        row.append((x,y))
    rows[2]=row
    rows[3] += [(pos(k)|P,sum(pos(i) for i in (4,5,6,7,10,11,12,13,14,15))) for k in (8,9)]
    rows[3] += [(pos(k)|Q,sum(pos(i) for i in (12,13,14,15))) for k in (10,11)]
    return rows

def selector(x):
    top = x & 32767
    c = old_oracle(top,'base')
    if c//2==4 and x&pos(16): return 1
    if c//2==5 and x&pos(17): return 3
    return c

def flags_check():
    # Include every logical input consistent with P => X1, Q => X3.
    rows=dnf()
    count=0
    codes=[set() for _ in range(16)]
    for x in range(1<<17):
        if x&pos(16) and not x&pos(1):continue
        if x&pos(17) and not x&pos(3):continue
        v=selector(x)
        y=sum(1<<i for row,i in zip(rows,(1,2,3,0))
              if any((x&p)==p and not x&n for p,n in row))
        assert v==y
        if not y:
            assert not x
            codes[0].add(0)
        else:
            scope=pos(y) if y not in (6,7) else pos(y)|pos(y-4)
            assert (x&scope).bit_count()==1
            codes[y].add(x&scope)
        count+=1
    assert all(len(s)==(2 if i in (6,7) else 1) for i,s in enumerate(codes))
    print("logical inputs checked against all four formulas",count)

def expand(r,t,b):
    # Each group may be split in two. Nonempty parts act by OR. Entries
    # are bit sets of part indices. We also count elementary conjunctions.
    parts=[]; flags=[0]*17
    for k in range(1,16):
        n={1:b,3:t-b}.get(k,0)
        for size,marked in ((n,True),(r-n,False)):
            if not size:continue
            flag=1<<len(parts)
            flags[k-1]|=flag
            if marked:flags[15 if k==1 else 16]|=flag
            parts.append((k,marked,size))
    def merge(mask):
        out=0
        for j,f in enumerate(flags):
            if mask>>j&1: out|=f
        return out
    def weight(mask):
        return sum(n for j,(_,_,n) in enumerate(parts) if mask>>j&1)
    # Each bit of a Python integer is the value on one assignment.
    N=1<<len(parts)
    full=(1<<N)-1
    truth=[(full//((1<<(1<<j))+1))<<(1<<j) for j in range(len(parts))]
    def any_truth(mask):
        v=0
        for k,val in enumerate(truth):
            if mask>>k&1:v|=val
        return v
    masks=[];counts=[]
    for row in dnf():
        f=0;occurs=0;length=0
        for positives,negatives in row:
            term=full ^ any_truth(merge(negatives))
            ways=1
            for i,block in enumerate(flags):
                if positives>>i&1:
                    term &= any_truth(block)
                    ways *= weight(block)
            if ways:occurs|=merge(positives|negatives)
            length+=ways
            f|=term
        used=sum(1<<j for j,bit in enumerate(truth) if (f^(f>>(1<<j)))&(full^bit))
        assert occurs==used
        masks.append(((1<<len(parts))-1)^used)
        counts.append(length)
    expected = [merge(pos(1)|pos(4)|pos(5)),merge(pos(1)|pos(8)|pos(9)),
                merge(7)^merge(pos(16)|pos(17)),0]
    assert masks==expected
    assert counts==[8*r]*3+[8*r+4*r*r+2*r*t]
    if r==1:
        assert distance(masks)==(6*r-t,6*r-t+2*b)
    return masks,parts

def min_edit(masks,parts):
    # Independent transportation DP. Group identical columns, enumerate
    # all assignments to heights 0,1,2,3 and all row permutations.
    r=sum(n for _,_,n in parts)//15
    ans=10**6
    for perm in permutations(masks):
        cols=sorted(sum([[sum(1<<i for i,m in enumerate(perm) if m>>j&1)]*n
                        for j,(_,_,n) in enumerate(parts)],[]))
        costs=[[(m^((1<<k)-1)).bit_count() for k in range(4)] for m in cols]
        @lru_cache(None)
        def dp(left):
            j=sum(left)-1
            if j<0:return 0
            return min(costs[j][k]+dp(left[:k]+(n-1,)+left[k+1:])
                       for k,n in enumerate(left) if n)
        ans=min(ans,dp((8*r,4*r,2*r,r)))
        dp.cache_clear()
    return ans

def q4_examples():
    # Give cost excess 2 with exact distances 2 or 4. Distance 6 is
    # the untweaked group construction above at r=1,t=b=0.
    for target in (2,4):
        from background.check48 import specified,terms
        conditions = [[(1<<i,n) for i,n in row] for row in terms(4,1)] if target==4 else [
          [(pos(i),32768-(1<<i)) for i in range(1,16) if (i>>j)&1] for j in range(4)]
        tweaks=(1,2) if target==2 else (1,)
        conditions[3]=[(p,n | (pos(p.bit_length()-8) if p.bit_length()-8 in tweaks else 0))
                       for p,n in conditions[3]]
        Y=[]
        for x in range(32768):
            k=x.bit_length() if target==2 else specified(x,1)
            if k-8 in tweaks and x&pos(k-8):k-=8
            assert k==sum(1<<i for i,row in enumerate(conditions)
                          if any(x&p==p and not x&n for p,n in row))
            if not k:assert not x
            elif target==4 and k==3:assert (x&5).bit_count()==1
            else:assert x&pos(k)
            Y.append(k)
        S=[sum(pos(j) for j in range(1,16)
               if all(not ((Y[x]^Y[x^pos(j)])>>i&1) for x in range(32768))) for i in range(4)]
        assert sum(m.bit_count() for m in S)==9 and distance(S)==(target,target)
        assert all(len(row)<=15 and all(not m&(p|n) for p,n in row) for row,m in zip(conditions,S))
        print("q=4 delta=2, 32768 inputs, omitted sizes",sorted((x.bit_count() for x in S),reverse=True),"D1",target)

def main():
    flags_check()
    q4_examples()
    cases=0
    for r in range(1,10):
        for t in range(r+1):
            for b in range(t+1):
                masks,parts=expand(r,t,b)
                q=max(4,(4*r+2*t).bit_length()+1)
                assert r*((1<<(q-1))+4*r+2*t)<=r*((1<<q)-1)
                if r<=2:
                    assert min_edit(masks,parts)==6*r-t+2*b
                    print("r,t,b",r,t,b,"smallest q from term bound",q,"D_size",6*r-t,"D1",6*r-t+2*b)
                cases+=1
    print('family parameters r=1..9, full grouped truth tables',cases)
    print('PASS')

if __name__=='__main__':main()
