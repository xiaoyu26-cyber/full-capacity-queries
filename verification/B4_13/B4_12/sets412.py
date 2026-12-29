"""Finite checks of the set repair costs, including repeated occurrences.
No assumption that every family here has a realizing answer function.
"""
from itertools import combinations_with_replacement
if not __debug__:
    raise SystemExit("Do not use -O")

def sets(types,k):
    return tuple(sum(1<<i for i,t in enumerate(types) if (t>>j)&1)
                 for j in range(k))

def take(s,n):
    for _ in range(max(0,s.bit_count()-n)):
        s &= s-1
    return s

def repair(n):
    checked=0
    repeated=0
    # C <= P, and rows 4, 5, 6. Column type: 0,1,3 for P,C plus three bits.
    types=[a+4*b for a in (0,1,3) for b in range(8)]
    for pattern in combinations_with_replacement(types,n):
        P,C,B,D,E=sets(pattern,5)
        w=max((P|B).bit_count(),(C|B|D|E).bit_count())
        c=(P&~C).bit_count()
        candidates=(D|E)&~(P|B)
        gap=(P|B|D|E).bit_count()-w
        assert 0<=gap<=c and gap<=candidates.bit_count()
        erased=take(candidates,gap)
        assert (P|B|(D&~erased)|(E&~erased)).bit_count()<=w
        cost=(erased&D).bit_count()+(erased&E).bit_count()
        # Minimal possible slack of B given fourth-layer feasibility.
        slack=(B|D|E).bit_count()-B.bit_count()
        assert cost<=c+slack
        repeated+=int(cost>gap)
        checked+=1
    print("repeat-cost cases",checked,"with repeated erasures",repeated)
    assert repeated>0

def second_layer(n):
    checked=0
    # I = second row, P <= I, U = fourth row, V = fifth row.
    types=[a+4*b for a in (0,1,3) for b in range(4)]
    for pattern in combinations_with_replacement(types,n):
        I,P,U,V=sets(pattern,4)
        for w in range((P|U).bit_count(),n+1):
            d=w-P.bit_count()
            gap=max(0,(P|U|V).bit_count()-w)
            V1=V&~take(V&~(P|U),gap)
            req=P|U|V1
            assert req.bit_count()<=w
            assert gap<=max(0,U.bit_count()+V.bit_count()-d)
            for capacity in range(max(I.bit_count(),w),n+1):
                a=capacity-I.bit_count()
                b=max(0,d-a)
                loss=max(0,(I|req).bit_count()-capacity)
                assert loss<=b and loss<=(I&~req).bit_count()
                I1=I&~take(I&~req,loss)
                assert (I1|req).bit_count()<=capacity and not P&~I1
                checked+=1
    print("second- and third-layer cases",checked)

repair(5)
second_layer(6)
print("PASS")
