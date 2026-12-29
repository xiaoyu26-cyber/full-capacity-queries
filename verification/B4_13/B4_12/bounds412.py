"""Exact vertex check of normalized inequalities in Sec. 9, standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
if not __debug__:
    raise SystemExit("Do not use -O")

def det(A):
    (a,b,c),(d,e,f),(g,h,i)=A
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def vertices(rows):
    # Each row is ax + by + cz <= d. Bounded domain. Check all triples.
    for triple in combinations(rows,3):
        A=[r[:3] for r in triple]
        s=det(A)
        if s == 0:
            continue
        p=tuple(Q(det([[r[3] if j==k else r[j] for j in range(3)]
                        for r in triple]),s) for k in range(3))
        if all(sum(r[j]*p[j] for j in range(3)) <= r[3] for r in rows):
            yield p

def audit(kind):
    # z >= 0 is sufficient since the upper bound under test is positive.
    f={"dominant":Q(0),"second_triangle":Q(1,8),"other":Q(0)}[kind]
    points=set()
    for i,j in product(range(2),repeat=2):
        rows=[(-1,0,0,0),(8,0,0,3),(1,-2,0,0),(0,2,0,1),
              (0,0,-1,0),(0,0,2,1)]
        s,t=1-2*i,1-2*j
        rows.extend([(4*s,0,0,s),(2*t,4*t,0,t)])
        # e = i (x-1/4) + j (x/2+y-1/4), each branch closed.
        def bound(b=0, multiplier=0, slope=0):
            # z <= b + multiplier*e + slope*x
            rows.append((-slope-multiplier*(i+Q(j,2)),-multiplier*j,1,
                         b-multiplier*Q(i+j,4)))
        if kind=="dominant":
            bound(Q(1,4),1)
            bound(Q(1,8),0,2)
        elif kind=="second_triangle":
            bound(Q(3,8),1)
            bound(Q(3,4),0,-1)
            bound(Q(1,4),2)
            bound(Q(1,8),1,2)
        else:
            bound(Q(3,8))
            bound(Q(1,8),0,1)
        points.update(vertices(rows))
    assert points
    gap,p=max((5*z-1-x-6*y-f,(x,y,z)) for x,y,z in points)
    assert gap<=0,(kind,gap,p)
    print(kind,"vertices",len(points),"max(5z-1-x-6y-f)",gap,
          "at",tuple(map(str,p)))

for case in ("dominant","second_triangle","other"):
    audit(case)
print("PASS")
