"""Decode full direction words by weight-loss windows at two launch sizes."""
from itertools import product
from fractions import Fraction as F
from ring_direction_word import words
from ring_affinity import dot, multiplier, trial_bound, exp_bracket


def decoder(r):
    if r==2:
        return [[(1,12),(2,13)],[(1,3),(2,3)]]
    assert r==3
    return [[(1,4,6),(8,10,13)],[(1,4,12),(8,10,11)],
            [(8,9,12),(1,9,11)],[(1,9,12),(8,9,11)]]


def paths(r):
    sites = [0,1,-2] if r==2 else [0,1,4,6]
    table = {obs:k for k,group in enumerate(decoder(r)) for obs in group}
    leaves = set()
    accepted = [0]*len(table)
    for signs in product((-1,1),repeat=len(sites)):
        edges = sorted(((y-x)%14,i,j) for i,x in enumerate(sites) for j,y in enumerate(sites)
                       if signs[i]==1 and signs[j]==-1)
        assert len(set(d for d,i,j in edges))==len(edges)
        def visit(live,X,losses,skips,turns):
            event = next((edge for edge in edges if edge[1] in live and edge[2] in live
                          and edge[0]>max(losses+skips,default=0)),None)
            if not event:
                leaves.add(losses)
                if losses in table:
                    assert not skips
                    j = table[losses]
                    assert turns==tuple(map(int,format(j,'0%db'%(r-1))))
                    accepted[2*j+int(signs[0]==1)] += 1
                return
            d,i,j = event
            visit(live,X,losses,skips+(d,),turns)
            if len(live)==2:
                visit(live-{i},j,losses+(d,),skips,turns)
                return
            for keep,lose in [(i,j),(j,i)]:
                active = X in (i,j)
                visit(live-{lose},keep if active else X,losses+(d,),skips,
                      turns+(int(X!=keep),) if active else turns)
        visit(set(range(len(sites))),0,(),(),())
    assert all(c==1 for c in accepted)
    return len(leaves),sum(accepted)


def limits(r,kappa):
    q = F(kappa,kappa+2)
    rho = (q-F(1,10000))*(q/2)**r
    P,Q = list(words(r,0)),list(words(r,-1))
    lo,hi = multiplier(P,Q)
    assert max(hi)<2 and min(lo)>F(1,2)
    A = max(dot(P,hi),dot(Q,[1/x for x in lo]))
    B = 1-rho*(1-A)+F(1,10**10)
    return trial_bound(B),B,rho


if __name__=="__main__":
    assert exp_bracket(10)[0]>10000
    assert 50-F(70000,3200)*F(120,119)>27
    assert 8/exp_bracket(27,80)[0]+1/exp_bracket(115,250)[0]<F(2,10**11)
    for r in (2,3):
        print("r, distinct paths, accepted",r,*paths(r))
        for kappa in (8,198):
            print("rate and sufficient cap",kappa,limits(r,kappa)[0])
