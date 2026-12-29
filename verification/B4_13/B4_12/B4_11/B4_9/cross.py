"""Two explicit q=4, r=1 tests. Python 3.10+, run without -O."""
from itertools import permutations
from functools import cache
if not __debug__:
    raise SystemExit('Please remove -O')

def pos(j): return 1 << (j-1)
def pair(j): return pos(2*j) | pos(2*j+1)
a,b,c,d,e,f,h = (pair(j) for j in range(1,8))
z = pos(1)
a1,b1,c1,d1,e1,f1,h1 = (pos(2*j+1) for j in range(1,8))
high = e|f|h

def oracle(x,mode):
    t = x.bit_length()//2
    if t >= 5:
        if mode=='B' and t==5 and x&a1:
            return 3
        return 2*t + int(bool(x&pos(2*t+1)))
    A,B,C,D = [int(bool(G&x)) for G in (a,b,c,d)]
    k = ((3,1,3,1,3,1,3,1) if C else (0,1,2,3,4,4,2,2))[A+2*B+4*D]
    if mode=='A' and k==4 and x&z:
        return 1
    if k==0:
        return int(bool(x&z))
    marker = (a1|c1) if k==3 else pos(2*k+1)
    return 2*k+int(bool(x&marker))

def terms(mode):
    # (positive bits, negative bits) are conjunctions. Each row is an OR.
    rows = [[],[],[],[]]
    def add(i,positive,negative):
        assert not positive&negative
        rows[i].append((positive,negative))
    for k in (5,6,7):
        larger = sum(pair(j) for j in range(k+1,8))
        for bit in (2*k,2*k+1):
            for i in range(3):
                if (k>>i)&1:
                    add(i,pos(bit),larger | (a1 if mode=='B' and k==5 and i==2 else 0))
        add(3,pos(2*k+1),larger)
    if mode=='B':  # highest group 5, redirected to the odd member of group 1
        for bit in (10,11):
            add(3,pos(bit)|a1,f|h)
    for member in (0,1):
        A,B,C,D = (pos(2*j+member) for j in (1,2,3,4))
        add(0,C,high)
        add(0,A,high|d)
        add(1,C,high|a)
        add(1,B,high|c)
        add(2,D,high|c|b|(z if mode=='A' else 0))
        # Odd output for high codes 1,2,3 and 0, respectively.
        add(3,a1|C,high)
        add(3,b1|D,high|c)
        if mode=='A': add(3,z|D,high|c|b)
    add(3,a1,high|c|d)
    add(3,b1,high|c|a)
    add(3,c1,high|a)
    add(3,d1,high|b|c)
    add(3,z,high|a|b|c|d)
    assert max(map(len,rows))<=15
    return rows

def distance(sets):
    # Assign to each column a height 0..3 (prefix of rows retaining it).
    # Optimize total Hamming distance over all heights and row permutations.
    target = (7,3,1,0)
    def solve(order):
        @cache
        def dp(t,left):
            if t==0: return 0
            ans = 1000
            for k,n in enumerate(left):
                if n:
                    nxt = list(left)
                    nxt[k] -= 1
                    err = sum(bool(row&pos(t)) != (j<k) for j,row in enumerate(order))
                    ans = min(ans,err+dp(t-1,tuple(nxt)))
            return ans
        return dp(15,(8,4,2,1))
    size = sum(abs(i-j) for i,j in zip(sorted((m.bit_count() for m in sets),reverse=True),target))
    return size,min(solve(order) for order in permutations(sets))

def audit(mode):
    terms4 = terms(mode)
    Y = [oracle(x,mode) for x in range(32768)]
    seen = [set() for _ in range(16)]
    for x,y in enumerate(Y):
        fbits = [any(x&p==p and not x&n for p,n in row) for row in terms4]
        assert y == sum(int(v)<<i for i,v in zip((1,2,3,0),fbits))
        if y==0:
            assert x==0
        elif y in (6,7):
            proj = x & (a|c)
            assert bool(proj&a) != bool(proj&c)
            # For odd code 7 the odd member hits. Even code 6 forces the even one.
            proj = x & (pos(y-4)|pos(y))
            assert proj.bit_count()==1
        else:
            proj = x&pos(y)
            assert proj
        seen[y].add(proj if y else 0)
    assert all(1<=len(v)<=2 for v in seen)
    S = []
    for row,i in zip(terms4,(1,2,3,0)):
        ignored = sum(pos(j) for j in range(1,16)
                 if all(((Y[x]^Y[x^pos(j)])>>i)&1==0 for x in range(32768)))
        assert all(not ignored&(p|n) for p,n in row)
        S.append(ignored)
    assert S == [b|z,d|z,a if mode=='A' else z|pos(2),0]
    distances = distance(S)
    assert distances == (5,7 if mode=='A' else 5)
    print(mode,'inputs',len(Y),'row terms',list(map(len,terms4)), 'ignored',
          [[j for j in range(1,16) if s&pos(j)] for s in S],
          'D_size, D1',distances,'cost',sum(15-s.bit_count() for s in S))
if __name__=='__main__':
    for mode in ('A','B'):
        audit(mode)
    print('PASS')
