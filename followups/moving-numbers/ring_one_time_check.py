"""Independent forward calculation with absolute sites, all labels and directions."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from ring_late_moments import graded
from ring_one_time import launches, graph, path_counts


def forward(n,s,steps):
    T = graded(2,abs(s))
    batch = Counter(tuple(sorted(zip((0,0,1,2),(2,2 if s>=0 else 3,1,0),signs)))
                    for signs in product((-1,1),repeat=4))
    absorbed = 0
    for k in range(steps+1):
        yield F(absorbed,16*120**k)
        if k==steps:
            break
        out = Counter()
        absorbed *= 120
        for state,mass in batch.items():
            stay = 10-len(state)
            for i,(z,a,d) in enumerate(state):
                dest = tuple(sorted(state[:i]+(((z+d)%n,a,d),)+state[i+1:]))
                out[dest] += 12*mass
            for i,j in combinations(range(len(state)),2):
                z,a,d = state[i]
                w,b,e = state[j]
                if z!=w:
                    continue
                stay -= 1
                if len(state)==2:
                    absorbed += 12*mass
                    continue
                rest = state[:i]+state[i+1:j]+state[j+1:]
                for x,v in enumerate(T[a][b]):
                    if not v:
                        continue
                    options = [f for t,f in ((a,d),(b,e)) if x==t] or [-1,1]
                    count = F(12*v,len(options))
                    assert count.denominator==1
                    for heading in options:
                        dest = tuple(sorted(rest+((z,x,heading),)))
                        out[dest] += int(count)*mass
            out[state] += 12*stay*mass
        batch = out
        assert absorbed+sum(out.values())==16*120**(k+1)


if __name__=="__main__":
    for s in (0,1,-1):
        g = graph(5,[launches(5)],s)
        values = [F(c[0],16*g[2]**k) for k,c in enumerate(path_counts(g,7))]
        assert values==list(forward(5,s,7))
        assert values[:5]==[0]*5
        print("signed choice and fifth tick",s,values[5])
