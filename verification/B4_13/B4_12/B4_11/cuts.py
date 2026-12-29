"""Rooted tensor unfoldings, subset prices and independent matching."""
from collections import Counter
from itertools import permutations,product
from matching import cost
def from_cuts(rows,n):
    # log2 of rank: one independent binary index per covered column.
    q=len(rows)
    F=(1<<q)-1
    ranks=[len(set().union(*(s for i,s in enumerate(rows) if m>>i&1))) for m in range(F+1)]
    counts=[n-ranks[F^m] for m in range(F+1)]
    for i in range(q):
        for m in range(F+1):
            if m>>i&1:counts[m]-=counts[m^(1<<i)]
    pat=Counter(sum(1<<i for i,s in enumerate(rows) if j in s) for j in range(n))
    assert all(counts[k]==pat[k] for k in range(F+1))
    return [(k,v) for k,v in enumerate(counts) if v]
def via_prices(rows,r):
    q=len(rows);n=r*((1<<q)-1)
    targets=[r*((1<<(q-i-1))-1) for i in range(q)]
    delta=sum(targets)-sum(map(len,rows))
    best=q*n
    for order in permutations(rows):
        if sum(abs(len(x)-y) for x,y in zip(order,targets))>=best:continue
        pat=from_cuts(order,n)
        price_max=0
        for B in range(1<<(q-1)):
            P=[(B&((1<<h)-1)).bit_count() for h in range(q)]
            value=sum(v*min((k>>h).bit_count()+P[h] for h in range(q)) for k,v in pat)
            value-=sum(a for i,a in enumerate(targets) if B>>i&1)
            price_max=max(price_max,value)
        best=min(best,delta+2*price_max)
    return best
def direct_rank(rows):
    # Rows 2 and 3 versus the root and rows 1 and 4. Drop source bits
    # absent from every row. They only duplicate the flattening columns.
    import numpy as np
    sources=sorted(set().union(*rows))
    def pattern(s,x):
        return tuple(x[k] for k,j in enumerate(sources) if j in s)
    assignments=list(product((0,1),repeat=len(sources)))
    left={}; entries=[]
    for j,x in enumerate(assignments):
        v=(pattern(rows[1],x),pattern(rows[2],x))
        entries.append((left.setdefault(v,len(left)),j))
    W=np.zeros((len(left),len(assignments)))
    for i,j in entries:W[i,j]=1
    assert np.all(W.sum(axis=0)==1)
    assert np.array_equal(W@W.T,np.diag(W.sum(axis=1)))
    return np.linalg.matrix_rank(W)
def main():
    for b in (0,1):
        rows=[{0,3,4},{0,7,8},{b,1+b},set()]
        ranks=[1<<len(s) for s in rows]
        pair=1<<len(rows[1]|rows[2])
        assert direct_rank(rows)==pair
        print("b",b,"single ranks",ranks,"rank(2,3)",pair,"loss-distance",via_prices(rows,1))
        assert via_prices(rows,1)==cost(rows,1)==5+2*b
    examples=0
    for r in (1,2,3):
        for t in range(r+1):
            for b in range(t+1):
                X=lambda j:set(range(r*(j-1),r*j))
                rows=[X(1)|X(4)|X(5),X(1)|X(8)|X(9),set(range(b,3*r-(t-b))),set()]
                for S in (rows,[set(range(15*r))]+rows):
                    assert via_prices(S,r)==cost(S,r)==6*r-t+2*b
                    examples+=1
    print('B4.10 examples',examples)
    # Not necessarily legal selectors: tests of the distance identity itself.
    for a,b in product(range(8),repeat=2):
        rows=[{i for i in range(3) if mask>>i&1} for mask in (a,b)]
        assert cost(rows,1)==via_prices(rows,1)
    import random
    rnd=random.Random(411)
    for _ in range(150):
        rows=[{i for i in range(7) if rnd.randrange(2)} for _ in range(3)]
        assert cost(rows,1)==via_prices(rows,1)
    print('arbitrary binary tables 64 + 150 PASS')
if __name__=='__main__':main()
