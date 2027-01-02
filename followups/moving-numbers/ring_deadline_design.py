"""Screen placements by exact tick probabilities mixed at a small grid of times."""
from itertools import combinations
from math import sqrt, exp, fsum
from ring_one_time import graph, path_counts, launches, A, E
from ring_blind_deadline import certificate, costs


def screen(n,last,rate=1):
    ts = [0,.25,.5,.75,1,1.5,2,3,4,6,8,12,16,24]
    if rate>1:
        ts = ts[:10]
    positions = [(0,0,i,j) for i in range(n) for j in range(n) if last==E or i<=j]
    settings = [launches(n,pos,last) for pos in positions]
    steps = int(ts[-1]*(4+6*rate)*1.6+30)
    assert ts[-1]*(4+6*rate)<700
    weights = []
    for t in ts:
        mu = t*(4+6*rate)
        z = [exp(-mu)]
        for k in range(1,steps+1):
            z.append(z[-1]*(mu/k))
        assert abs(fsum(z)-1)<1e-12
        weights.append(z)
    choices = []
    for s in (0,1):
        g = graph(n,settings,s,rate)
        series = list(zip(*path_counts(g,steps)))
        probs = []
        for row in series:
            ticks = [v/(16*g[2]**k) for k,v in enumerate(row)]
            probs.append([fsum(a*b for a,b in zip(w,ticks)) for w in weights])
        choices.append(probs)
    def candidates():
        for pos,x,y in zip(positions,*choices):
            for i,j in combinations(range(len(ts)),2):
                a,b = x[j]-x[i],y[j]-y[i]
                if 0<min(a,b) and max(a,b)<1:
                    gain = (sqrt(a)-sqrt(b))**2+(sqrt(1-a)-sqrt(1-b))**2
                    yield gain,pos,(ts[i],ts[j]),a,b
    return max(candidates(),key=lambda row:row[0])


if __name__=="__main__":
    for last,rate in ((E,1),(A,1),(E,8),(A,8)):
        gain,pos,times,x,y = screen(5,last,rate)
        print(last,rate,pos,times,round(x,10),round(y,10),"score %.9g"%gain)
