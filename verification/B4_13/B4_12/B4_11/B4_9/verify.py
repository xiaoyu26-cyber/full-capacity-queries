"""B.4.9. Exact finite reduction for r=1, 2<=q<=5. Python >=3.10, no -O."""
from itertools import combinations_with_replacement, product
from collections import Counter

if not __debug__:
    raise SystemExit('Please remove -O')

def profiles(q):
    a = tuple((1 << j)-1 for j in reversed(range(q)))
    for asc in combinations_with_replacement(range(q), q):
        d = asc[::-1]
        if any(sum(d[:i]) > sum(range(q-i,q)) for i in range(1,q+1)):
            continue
        p = next((i for i,v in enumerate(d) if v < q-i-1), q)
        assert d[:p] == tuple(range(q-1,q-1-p,-1))
        m = q-p
        assert m == 0 or (m >= 2 and d[p] <= m-2)
        for s in product(*(range(1 << v) for v in d)):
            yield a,d,s,p,m

def certify(a,d,s,p,m):
    q = len(a)
    delta = sum(a)-sum(s)
    H = sum(a[:p])-sum(s[:p])
    assert 0 <= H <= delta
    # Prefix protection, possibly including one or two residual rows.
    L = min(p,q-H.bit_length())
    assert 0 <= L <= p and H < (1 << (q-L))
    cost = sum(s[L:])
    for k in (1,2):
        if m >= k and H < (1 << (m-k)):
            cost = min(cost,sum(s[p+k:]))
    # Direct suffix packing, treating all rows as if disjoint.
    kept = 0
    for i in reversed(range(q)):
        kept = min(kept+s[i],a[i])
    cost = min(cost,sum(s)-kept)
    if cost <= delta:
        return 'basic'
    if m >= 3 and d[p:p+3] == (m-2,)*3 and H < (1 << (m-3)):
        A = 1 << (m-3)
        tri = s[p:p+3]
        slack = 3*(2*A-1)-sum(tri)
        common = max(0,A-1-slack)
        cost = min(cost,min(tri)-common+sum(s[p+3:]))
        if cost <= delta:
            return 'triangle'
        if H == slack == 0 and m >= 4:
            assert s[p+3] <= a[p+3]
            cost = min(cost,min(tri)-common+sum(s[p+4:]))
            if cost <= delta:
                return 'full'
    raise AssertionError((d,s,delta,cost))

def main():
    total = Counter()
    for q in range(2,6):
        counts = Counter()
        for case in profiles(q):
            method = certify(*case)
            counts[method] += 1
            if method != 'basic':
                a,d,s,p,m = case
                print(' ',method, 'd',d,'s',s,'delta',sum(a)-sum(s))
        print('q',q,'profiles',sum(counts.values()),dict(counts))
        total.update(counts)
    print('total',sum(total.values()),dict(total))
    assert sum(total.values())==19380
    print('PASS')

if __name__ == '__main__':
    main()
