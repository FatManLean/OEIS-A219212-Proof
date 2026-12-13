"""Independent full-grid and full-row checks. Python 3.10+."""
from itertools import product, combinations_with_replacement, groupby
from math import comb
from fractions import Fraction
from pathlib import Path

def output(grid):
    return tuple(tuple(min(line[k] for line in grid[max(0,i-1):i+2]
                           for k in range(max(0,j-1),min(3,j+2)))
                       for j in range(3)) for i in range(len(grid)))

R=list(product(range(3),repeat=3))
def direct(n):
    outputs=set()
    for g in combinations_with_replacement(R,n):
        a,b,c=zip(*g)
        if a<=b<=c:
            outputs.add(output(g))
    return len(outputs)

# Keep the actual last two rows. Each unresolved comparison is an index.
def extend(t,r):
    if any(r[j]>r[j+1] for j in t):
        return None
    return tuple(j for j in t if r[j]==r[j+1])

def machine():
    pad=(9,9,9)
    init=frozenset((pad,r,extend((0,1),r)) for r in R if r==tuple(sorted(r)))
    queue=[init]
    idx={init:0}
    graph=[]
    ends=[]
    for S in queue:
        end=set()
        out={}
        for a,b,t in S:
            end.add(output((a,b))[1])
            for c in R:
                if b>c:continue
                u=extend(t,c)
                if u is None:continue
                key=output((a,b,c))[1]
                out.setdefault(key,set()).add((b,c,u))
        row=[]
        for dest in out.values():
            D=frozenset(dest)
            if D not in idx:
                idx[D]=len(queue)
                queue.append(D)
            row.append(idx[D])
        graph.append(row)
        ends.append(len(end))
    return graph,ends

# Hardin's printed coefficients from highest power to constant.
coeff=list(map(Fraction,"""1/20922789888000 -1/201180672000 317/1046139494400
-409/37362124800 28001/114960384000 -1031/513216000 -342367/7315660800
3153317/1828915200 -2891026769/146313216000 -68017459/2612736000
19662024383/5748019200 -4114129211/102643200 80159944394683/435891456000
166453839809/1397088000 -2770211114939/605404800 3811038289/240240 -15029""".split()))
def polynomial(n):
    p=0
    for c in coeff:p=p*n+c
    return p

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    A,f=machine()
    assert len(A)==113
    print('Full-row states',len(A))
    v=[1]+[0]*(len(A)-1)
    counts=[0]
    for n in range(1,max(211,len(A)+29)):
        counts.append(sum(x*y for x,y in zip(v,f)))
        w=[0]*len(A)
        for i,row in enumerate(A):
            for j in row:w[j]+=v[i]
        v=w
    assert all(counts[n]==direct(n) for n in range(1,6))
    assert all(counts[n]==polynomial(n) for n in range(12,29+len(A)))
    assert (counts[11],polynomial(11))==(80116,80115)
    print('Direct grids n=1..5 passed. Cayley-Hamilton check passed. a(11), P(11)',counts[11],polynomial(11))
    path=Path(__file__).with_name('b219212.txt')
    if path.exists():
        data=[tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')]
        assert data==list(enumerate(counts[1:211],1))
        print('OEIS table matched for all 210 terms')
    for q in range(2,6):
        for k in range(1,8):
            values=(tuple(min(r[max(0,i-1):i+2]) for i in range(k)) for r in product(range(q),repeat=k))
            d=sum(1 for _ in groupby(values))-1
            assert d==([0,q-1,comb(q,2)+q-2][k] if k<3 else q**(k-2)*comb(q,2)+q**(k-1)-(1 if k==3 else (2*q-1)*q**(k-4))-1)
    print('Degree formula verified by enumeration for q=2..5 and width=1..7')
