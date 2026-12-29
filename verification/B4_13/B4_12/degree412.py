"""Sec. 3 and 9.2 integer checks. r factors out. Lists may include unrealizable graphs."""
from itertools import combinations_with_replacement
if not __debug__:
    raise SystemExit("Do not use -O")

def check(n):
    A=2**(n-3)
    count=0
    for increasing in combinations_with_replacement(range(n-1),n):
        d=increasing[::-1]
        if d[2]==n-2:
            continue
        pref=0
        for j,v in enumerate(d):
            pref+=v-(n-1-j)
            if pref>0:
                break
        else:
            count+=1
            beta=[2**v-1 for v in d]
            E=8*A-(n+1)-sum(beta)
            if d[0]==n-2:
                coef=6 if d[1]==n-2 else (9 if d[1]==n-3 else 12)
            elif d[0]==n-3:
                coef=11 if d[1]==n-3 else 15
            else:
                coef=16
            assert 4*E>=coef*A,(n,d,coef,E)
            # Sec. 9.2 uses A_outer = 8A.
            T=8*A
            assert T-2**d[0]-2*E<=3*A
            assert T-2**d[0]-2**d[1]-2*E<=A
            if n<6:
                continue
            l1,l2,l3=[sum(beta[i:]) for i in range(1,4)]
            if d[1]==n-2:
                assert l1-(A-1)<=E+2*A
                continue
            assert l1<=E+2*A
            if d[1]<=n-4:
                assert l2<=E
            else:
                assert l2<=E+A
                assert l3<=E
                if d[2]<=n-5:
                    assert 8*E>=27*A
                    assert l2<=E
    print("n",n,"compatible nontriangle profiles",count)
    return count

print("total",sum(check(n) for n in range(4,13)))
print("PASS")
