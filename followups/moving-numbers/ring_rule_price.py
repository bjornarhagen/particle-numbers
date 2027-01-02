"""Quantify the cost of a finite-time rule test with full retention."""
from fractions import Fraction as F
from itertools import product
from ring_serial import poisson
from ring_clock_laws import observe
from ring_finite_rules import finite
from ring_affinity import necessary, exp_bracket

UNIT = 10**14


def mixed(n,d,t,f,q):
    # IAI. First particle at zero faces + by reflection. Use both reflected starts.
    # i and j are relative positions of the middle and right particles.
    w,den = poisson(6*t,10**19)
    total = 0
    for b,c in product((-1,1),repeat=2):
        X = [[0]*n for _ in range(n)]
        S = P = [0]*n
        for mass in w:
            total += mass*(X[d][2*d%n]+X[-d][-2*d%n])
            def value(h,k,other,gap,weight):
                # Two competing parental headings h,k. Weight is twice the first probability.
                def pair(v):
                    return S[gap] if v==other else P[(gap*v)%n]
                return (weight*pair(h)+(2-weight)*pair(k))//2
            Y = []
            for i,row in enumerate(X):
                other = X[(i+b)%n]
                prev = X[i-1]
                shift = row[1:]+row[:1] if c==1 else row[-1:]+row[:-1]
                Y.append([l+r+h+3*z for l,r,h,z in zip(prev[-1:]+prev[:-1],other,shift,row)])
            for j in range(n):
                Y[0][j] += value(1,b,c,j,2-q)-X[0][j]
                Y[j][j] += value(c,b,1,-j,2-q)-X[j][j]
                v = value(1,c,b,j,1) if not f else value(1,-1,b,j,1)
                Y[j][0] += v-X[j][0]
            X = [[v//6 for v in row] for row in Y]
            a = [S[j-1]+S[(j+1)%n]+4*S[j] for j in range(n)]
            e = [2*P[j-1]+4*P[j] for j in range(n)]
            a[0] += UNIT-S[0]
            e[0] += UNIT-P[0]
            S,P = [v//6 for v in a],[v//6 for v in e]
    lo = F(total,8*UNIT)/den
    return lo,lo+1-sum(w)/den+F(2*len(w),UNIT)


if __name__ == "__main__":
    # Six-site near tie. The only difference is II. IAA sees identical probabilities.
    b0,b1 = finite(None)
    r0,r1 = finite((0,1))
    v0,v1 = finite((0,2))
    x,y = F(".0625199"),F(".062867")
    assert x < 2*r0+v0-2*b1 < 2*r1+v1-2*b0 < 2*r0-b1 < 2*r1-b0 < y
    cost = necessary([x,1-x],[y,1-y])
    assert cost>6200000
    print("six-site binary lower bound",cost)
    # Thirty-two-site alternative with known p=1.
    both = observe(32,8,16,[170])
    u,v = both[170,0][1],both[170,1][0]
    cut = F(".7916")
    assert u+F(".0174") < cut < v-F(".0174")
    for f,cuts in enumerate(((".11468",".09206"),(".12342",".10081"))):
        rows = [mixed(32,15,21,f,q) for q in range(3)]
        print("II bit, three probabilities",f,*[float(a) for a,b in rows])
        for j,t in enumerate(cuts):
            assert rows[j][0]-F(".01128")>F(t)>rows[j+1][1]+F(".01128")
    e = sum(2/exp_bracket(2*m*d*d)[0] for m,d in
            ((10000,F(".0174")),(24000,F(".01128"))))
    assert e < F(".01")
    print("44000 launches, upper failure bound",float(e))
