"""Independent distances via minimum-weight assignment. Requires scipy."""
from itertools import permutations
from scipy.optimize import linear_sum_assignment

def cost(rows,r):
    q=len(rows)
    n=r*((1<<q)-1)
    want=[r*((1<<(q-i))-1) for i in range(1,q+1)]
    assert all(set(s)<=set(range(n)) for s in rows)
    best=q*n
    for order in permutations(rows):
        if sum(abs(len(x)-y) for x,y in zip(order,want))>=best: continue
        cols=[sum(int(j in row)<<i for i,row in enumerate(order)) for j in range(n)]
        ref=[sum(int(j<w)<<i for i,w in enumerate(want)) for j in range(n)]
        W=[[(x^y).bit_count() for y in ref] for x in cols]
        u,v=linear_sum_assignment(W)
        best=min(best,sum(W[i][j] for i,j in zip(u,v)))
    return best

def check():
    for S,result in [([set(range(2,7)),{0,1,2},{0},set()],2),
                     ([set(range(1,7)),{1},{3},{0}],4)]:
        assert cost([set(range(15))]+S,1)==result
    print("q=5 delta 2 examples, first two OK")
    for r in range(1,6):
        # Check core distances even when the DNF bound needs more than 4 questions.
        for t in range(r+1):
            for b in range(t+1):
                X=lambda j:set(range(r*(j-1),r*j))
                Z=[X(1)|X(4)|X(5),X(1)|X(8)|X(9),set(range(b,3*r-(t-b))),set()]
                for q in (4,5):
                    S=Z if q==4 else [set(range(15*r))]+Z
                    assert cost(S,r)==6*r-t+2*b
        print("r",r,"q=4,5 assignments OK",(r+1)*(r+2))
if __name__=='__main__':check()
