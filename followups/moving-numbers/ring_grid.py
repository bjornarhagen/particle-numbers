"""Search one fixed placement with a score certified by four coefficients."""
from fractions import Fraction as F
from itertools import product,combinations
from ring_cubic import responses,interval
from ring_scores import cost,check,control

CAP=F(1,2)
GRID=tuple(map(F,("1/10","1/5","1/2","1","2")))
HOLD=F(3,4)


def launch(q,x,y):
    pair=[responses(a,q,x,y) for a in (0,1)]
    rows=[]
    slopes={F(0),F(1)}
    for r in pair:
        points=list(zip(*(interval(col,0,CAP) for col in zip(*r))))
        rows.append(points)
        for (z,_,u),(w,_,v) in combinations(points,2):
            if z!=w:
                c=(u-v)/(w-z)
                if 0<c<1:
                    slopes.add(c)
    def gap(c):
        low=min(t+c*z for z,_,t in rows[0])
        high=max(t+c*z for z,_,t in rows[1])
        return low-high,c,(low+high)/2
    g,c,t=max(map(gap,slopes))
    if g<=0 or c in (0,1):
        return None
    d,v=check(pair,c,t,CAP,depth=0)
    assert d==g/2
    return cost(d,v),x,y,c,t


def grid(q):
    return sorted(r for x,y in product(range(5),repeat=2) if (r:=launch(q,x,y)))


if __name__=="__main__":
    winner=None
    for q in GRID:
        valid=grid(q)
        if not valid:
            print(q,"none in this search")
            continue
        n,x,y,c,t=valid[0]
        winner=min(winner or (n,q,x,y),(n,q,x,y))
        print(q,len(valid),x,y,float(c),float(t),n,control(q))
    n,q,x,y=winner
    out=launch(HOLD,x,y)
    print("fixed winning placement tested at",HOLD,out[0] if out else None,control(HOLD))
