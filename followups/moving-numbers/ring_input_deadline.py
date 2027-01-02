"""A finite one-bit measurement after two correlated inputs. No derivatives."""
from fractions import Fraction as F
from itertools import product, combinations
from collections import Counter
from ring_positive_eight import table8
from ring_input_clock import source
from ring_six_readings import donor
from ring_one_time import canonical, path_counts
from ring_blind_deadline import bounds, costs


def instrument(n,rate,mode):
    # Z is 0, the prepared source is 1. Mode 0 resets both, 1 takes Z, 2 takes R.
    clock = 3+3*rate
    ids,states = {():0},[()]
    def number(s):
        key = canonical(n,s)
        if key not in ids:
            ids[key] = len(states)
            states.append(key)
        return ids[key]
    start = Counter(number(tuple(zip((0,1,0),(0,1,2),ds)))
                    for ds in product((-1,1),repeat=3))
    rows = []
    for s in states:
        edges = Counter()
        for i,(a,z,d) in enumerate(s):
            key = number(s[:i]+((a,(z+d)%n,d),)+s[i+1:])
            edges[key] += 2
        for i,j in combinations(range(len(s)),2):
            a,z,d = s[i]
            b,w,e = s[j]
            if z!=w:
                continue
            if len(s)==2:
                edges[0] += 2*rate
                continue
            x,t,f = s[3-i-j]
            if a==b:
                options = [d,e]
            elif mode==0:
                options = [-1,1]
            else:
                h = d if a==mode-1 else e
                options = [h,h]
            for h in options:
                edges[number(((0,t,f),(0,z,h)))] += rate
        stay = 2*clock-sum(edges.values())
        assert stay>=0
        edges[ids[s]] += stay
        rows.append(list(edges.items()))
    return rows,[list(start.items())],2*clock


def calibrate(n,rate,times,steps):
    parts = []
    for mode in range(3):
        g = instrument(n,rate,mode)
        seq = [2*y[0] for y in path_counts(g,steps)]
        # The shared routine expects 16 sign choices and mean 10*t.
        parts.append([bounds(seq,g[2],F(t)*(3+3*rate)/10) for t in times])
    return list(zip(*parts))


def reading(T,R,basis):
    a = sum(x*donor(T,7,i) for i,x in enumerate(R))
    b = sum(x*donor(T,i,7) for i,x in enumerate(R))
    assert min(a,b,1-a-b)>=0
    return tuple((1-a-b)*x+a*y+b*z for x,y,z in zip(*basis))


if __name__=="__main__":
    T = table8(0)
    for rate in (1,8):
        ts = (F(1,2),1,2,4,8)
        for t,cal in zip(ts,calibrate(5,rate,ts,400)):
            x,y = [reading(T,source(T,2,F(c)),cal) for c in (1,-1)]
            assert max(x[1]-x[0],y[1]-y[0])<F(1,10**20)
            print(rate,t,"%.9g %.9g"%(float(x[0]),float(y[0])),*costs(x,y))
