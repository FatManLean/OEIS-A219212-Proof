from itertools import product
from collections import defaultdict
from functools import lru_cache
from math import comb

rows=list(product(range(3),repeat=3))
def accept(t,r):
    return all(not t>>i&1 or r[i]<=r[i+1] for i in (0,1))
def equal(r):
    return (r[0]==r[1])+2*(r[1]==r[2])
def horizontal(r):
    return min(r[:2]), min(r[1:])
def meet(a,b):
    return min(a[0],b[0]), min(a[1],b[1])

@lru_cache(None)
def edges(r,t,p):
    return [(meet(p,horizontal(s)), (s,t&equal(s),meet(horizontal(r),horizontal(s))))
            for s in rows if s>=r and accept(t,s)]

def graph():
    start=frozenset((r,equal(r),horizontal(r)) for r in rows if accept(3,r))
    states=[start]
    ids={start:0}
    adj=[]
    final=[]
    for S in states:
        final.append(len({p for r,t,p in S}))
        moves=defaultdict(set)
        for state in S:
            for label,dest in edges(*state):
                moves[label].add(dest)
        line=[]
        for dest in moves.values():
            D=frozenset(dest)
            if D not in ids:
                ids[D]=len(states)
                states.append(D)
            line.append(ids[D])
        adj.append(line)
    return adj,final

def step(A,v):
    return [sum(v[j] for j in line) for line in A]

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    from pathlib import Path
    A,v=graph()
    print('Compressed states and labeled transitions',len(A),sum(map(len,A)))
    assert len(A)==95 and sum(map(len,A))==351
    a=[0]
    history=[]
    for n in range(1,211):
        a.append(v[0])
        if 12<=n<=29:history.append(v)
        v=step(A,v)
    delta=[]
    for i in range(17):
        delta.append(history[0][0])
        history=[[b-a for a,b in zip(x,y)] for x,y in zip(history,history[1:])]
    assert history==[[0]*95]
    assert delta[-1]==1
    # Check the actual typeset lists, including their order.
    from independent import polynomial
    import re
    note=Path(__file__).with_name('README.md').read_text(encoding='utf-8')
    def printed(after):
        block=note.split(after,1)[1].split('\n\n',2)[1]
        return [int(x) for x in re.findall(r'[0-9]+',block)]
    assert printed('through 11 the counts are')==a[1:12]
    assert printed('In increasing order the c[j] are')==delta
    for n in range(12,29):
        assert sum(c*comb(n-12,j) for j,c in enumerate(delta))==polynomial(n)==a[n]
    print('Printed initial counts, Newton coefficients and polynomial identity passed')
    print('All 95 residuals vanish. Newton coefficients',delta)
    print('Numerator from degree 1 to 28',[sum((-1)**i*comb(17,i)*a[n-i] for i in range(min(17,n)+1)) for n in range(1,29)])
    path=Path(__file__).with_name('b219212.txt')
    if path.exists():
        data=[tuple(map(int,line.split())) for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')]
        assert data==list(enumerate(a[1:],1))
        print('OEIS table matched for all 210 terms')
