"""Arithmetic check of the residual nontriangle cases in Section 5."""
from itertools import combinations_with_replacement
for m in range(3,13):
    A=1<<(m-3)
    n=0
    for D in combinations_with_replacement(range(m-1),m):
        d=D[::-1]
        if d[2]==m-2:continue
        if any(sum(d[:k])>sum(range(m-k,m)) for k in range(1,m+1)): continue
        n+=1
        beta=[(1<<t)-1 for t in d]
        E=8*A-m-1-sum(beta)
        L1=sum(beta[1:]);L2=sum(beta[2:])
        special=(d[:4]==(m-2,m-2,m-3,m-3))
        if m<=6:
            saving=max(0,A//2-1) if m==6 and special else 0
            assert L1-saving <= E+2*A
            assert L2-saving <= E
        if m>=5:
            assert 2*L1<=3*(E+2*A)
            assert 2*(L2-(A//2-1 if special else 0))<=3*E
            if special: assert 2*E>=3*A
            elif d[1]==m-2: assert 4*E>=7*A
            elif d[1]==m-3: assert 4*E >= (9 if d[0]==m-2 else 11)*A
            else:assert 4*E >= (12 if d[0]==m-2 else 15 if d[0]==m-3 else 16)*A
    print("m",m,"prefix-compatible nontriangle lists",n)
print("PASS")
