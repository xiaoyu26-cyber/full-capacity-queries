"""Column-type enumeration for the local set arguments in Sections 3 and 4."""
from itertools import combinations_with_replacement
if not __debug__: raise SystemExit("Remove -O")
def take(mask,n):
    assert 0<=n<=mask.bit_count()
    for _ in range(mask.bit_count()-n): mask&=mask-1
    return mask

def exhaust_repair(n):
    # 4 tail rows. Column code below 16: outside P. Otherwise inside P.
    total=extra=once=0
    for pattern in combinations_with_replacement(range(32),n):
        P=U=H=0
        rows=[0]*4
        for col,typ in enumerate(pattern):
            bit=1<<col
            if typ&16: P|=bit
            v=typ&15
            if v: U|=bit
            if v.bit_count()>=2: H|=bit
            for j in range(4):
                if v&(1<<j): rows[j]|=bit
        N=U&~P
        H&=N
        # Worst overflows for each realization occur at smallest w.
        low=max(U.bit_count(),P.bit_count())
        for w in range(low,n+1):
            d=w-P.bit_count()
            z=max(0,N.bit_count()-d)
            b=max(0,H.bit_count()-d)
            lost=take(N&~H,z-b)
            drop=take(P&~(U&~lost),b)
            assert ((P&~drop)|(U&~lost)).bit_count()<=w
            assert sum((r&lost).bit_count() for r in rows)==z-b
            # Third-layer drop b, second-layer additional cost at most b.
            assert ((U&~lost)&~P).bit_count()<=d+b
            assert 0<=b<=z
            if any(H&~r==0 and (P|r).bit_count()<=w for r in rows):
                assert b==0
            total+=1
            extra+=int(b>0)
            once+=int(z>0 and b==0)
    print("local repair",total,"positive z with b=0",once,"positive b",extra)
    assert min(extra,once)>0

def exhaust_majority(n):
    count=0
    for pattern in combinations_with_replacement(range(16),n):
        I,J,K,T=[sum(1<<j for j,t in enumerate(pattern) if t&(1<<k)) for k in range(4)]
        C=I&J&K
        pair=[J&K,I&K,I&J]
        Q=pair[0]|pair[1]|pair[2]
        w=(Q|T).bit_count()
        D=w-C.bit_count()
        d=[w-p.bit_count() for p in pair]
        for i,row in enumerate([I,J,K]):
            q=w-(row&Q).bit_count()
            assert q==sum(d)-d[i]-D
            assert (T&~row).bit_count()<=q
        count+=1
    print("majority and overlap",count)

def example():
    # Atom counts in T3: common, row 3 only, x/y, padding.
    best=10**9
    for p in range(63):
        for j in range(65):
            for k in range(3):
                if p+j+k<=63:
                    best=min(best,j+k+126-p-j+2*(2-k))
    assert best==67
    # Construct an attaining target with T3=P+{x}.
    P=set(range(62))
    I=set(range(127))
    J=P|set(range(127,191))
    K=I-{126}
    X,Y={191},{192}
    actual=[K,I,J,X,X,Y,Y,set(),set()]
    T2=K|X
    T3=P|X
    target=[set(range(255)),T2,T3]+[set(range(n-1))|X for n in (31,15,7,3,1)]+[set()]
    assert all(target[i]>=target[i+1] for i in range(8))
    assert [len(x) for x in target]==[255,127,63,31,15,7,3,1,0]
    assert sum(len(a-b) for a,b in zip(actual,target))==best
    print("abstract fixed-order example",best,"bound without b",66)

exhaust_repair(4)
exhaust_majority(6)
example()
print("PASS")
