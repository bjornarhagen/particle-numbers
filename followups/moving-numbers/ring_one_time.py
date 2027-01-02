"""One weight reading for the r=2 delayed distinction. Integer transition weights."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import exp, fsum


Y,A,E,X = range(4)


def canonical(n,actors):
    if len(actors)<=1:
        return ()
    smallest = min(a for a,_,_ in actors)
    return min(tuple(sorted((a,(pos-offset)*sign % n,d*sign) for a,pos,d in actors))
               for t,offset,sign in actors if t==smallest)


def launches(n,positions=(0,0,1,2),last=E):
    names = (Y,Y,A,last)
    return Counter(canonical(n,tuple(zip(names,positions,directions)))
                   for directions in product((-1,1),repeat=4))


def contact(i,j,s):
    # New name, first and second parent donation probabilities before retention
    if i>j:
        k,b,a = contact(j,i,s)
        return k,a,b
    if i==j:
        if i==Y:
            return X,0,0
        return i,F(1,2),F(1,2)
    if i==E or j==E:
        return (j,0,1) if i==E else (i,1,0)
    if i==Y and j==A:
        return Y,F(1,2),0
    if i==A and j==X:
        return X,0,F(10-s,18)
    raise ValueError((i,j))


def edges(n,state,s,rate,retention):
    scale = 72*retention.denominator
    total = scale*(4+6*rate)
    if not state:
        return {():total}
    out = Counter()
    for i,(t,z,d) in enumerate(state):
        step = state[:i]+((t,(z+d)%n,d),)+state[i+1:]
        out[canonical(n,step)] += scale
    for i,j in combinations(range(len(state)),2):
        a,z,f = state[i]
        b,w,g = state[j]
        if z!=w:
            continue
        if len(state)==2:
            out[()] += scale*rate
            continue
        k,u,v = contact(a,b,s)
        rest = tuple(x for t,x in enumerate(state) if t not in (i,j))
        if len(state)==3:
            rest = tuple((0,x,d) for _,x,d in rest)
            k = 0
        for d in (-1,1):
            weight = scale*rate*(1+retention*d*(u*f+v*g))/2
            assert weight==int(weight) and weight>=0
            if weight:
                out[canonical(n,rest+((k,z,d),))] += int(weight)
    hold = total-sum(out.values())
    assert hold>=0
    out[state] += hold
    return out


def graph(n,starts,s,rate=1,retention=F(1)):
    assert n>=3 and s in (-1,0,1) and isinstance(rate,int) and rate>0
    assert F(0)<=retention<=F(1)
    ids = {():0}
    states = [()]
    def number(key):
        if key not in ids:
            ids[key] = len(states)
            states.append(key)
        return ids[key]
    first = [[(number(x),v) for x,v in row.items()] for row in starts]
    rows = []
    for state in states:
        if len(state)==4:
            assert sorted(a for a,_,_ in state) in ([Y,Y,A,A],[Y,Y,A,E])
        row = edges(n,state,s,rate,retention)
        rows.append([(number(x),v) for x,v in row.items() if v])
    Q = (4+6*rate)*72*retention.denominator
    assert all(sum(w for j,w in row)==Q for row in rows)
    return rows,first,Q


def path_counts(g,steps):
    rows,first,Q = g
    v = [1]+[0]*(len(rows)-1)
    for k in range(steps+1):
        yield [sum(v[j]*w for j,w in row) for row in first]
        if k<steps:
            v = [sum(v[j]*w for j,w in row) for row in rows]


def evaluate(n,s,times,positions=(0,0,1,2),last=E,rate=1,retention=F(1)):
    g = graph(n,[launches(n,positions,last)],s,rate,retention)
    mean = (4+6*rate)*max(times)
    assert mean<700
    steps = int(mean+14*(mean+1)**0.5+40)
    values = [x[0]/(16*g[2]**i) for i,x in enumerate(path_counts(g,steps))]
    for t in times:
        mu = (4+6*rate)*t
        weights = [exp(-mu)]
        for k in range(1,len(values)):
            weights.append(weights[-1]*(mu/k))
        assert abs(fsum(weights)-1)<1e-12
        yield fsum(x*w for x,w in zip(values,weights))


if __name__=="__main__":
    ts = (1,2,4,8,16,32)
    trials = [list(evaluate(5,s,ts)) for s in (0,1,-1)]
    for t,(x,y,z) in zip(ts,zip(*trials)):
        print(t,"%.12g %.12g %+.9g"%(x,y,y-x))
        assert abs(y+z-2*x)<1e-13
    assert list(evaluate(5,0,(1,4),retention=F(0)))==list(evaluate(5,1,(1,4),retention=F(0)))
