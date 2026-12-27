"""263. Independent five-cost contrast and calibration checks."""
import argparse
import csv
from fractions import Fraction as Q
from math import floor, ceil, isqrt
from pathlib import Path

S = 2**80
HERE = Path(__file__).resolve().parent


def source(name, folder="", alt="constants"):
    path = HERE/(name+".csv")
    if not path.is_file():
        path = HERE.parent/folder/(alt+".csv")
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def value(name):
    out = {}
    for r in source(name):
        assert r["name"] not in out
        out[r["name"]] = r
    return out


def unpack(r):
    return Q(int(r["lo80"]), S), Q(int(r["hi80"]), S)


def add(*terms):
    return tuple(map(sum, zip(*terms)))


def times(*pairs):
    a, b = Q(1), Q(1)
    for u, v in pairs:
        nums = a*u, a*v, b*u, b*v
        a, b = min(nums), max(nums)
    return a, b


def scale(k, interval):
    a, b = [k*z for z in interval]
    return min(a, b), max(a, b)


def point(x):
    return Q(x), Q(x)


def minus(a, b):
    return a[0]-b[1], a[1]-b[0]


def ratio(a, b):
    assert b[0]*b[1] > 0
    y = [c/d for c in a for d in b]
    return min(y), max(y)


def absolute(z):
    return max(0, z[0], -z[1]), max(-z[0], z[1])



def root(x):
    lo = isqrt(floor(x[0]*S*S))
    hi = isqrt(floor(x[1]*S*S))
    return Q(lo,S), Q(hi+(hi*hi < x[1]*S*S), S)


def verify(details):
    recorded, tests = value("cases"), value("controls")
    def match(row, vals):
        assert int(row["lo80"]) == floor(S*vals[0]), row["name"]
        assert int(row["hi80"]) == ceil(S*vals[1]), row["name"]
        return unpack(row)
    def take(k, vals):
        return match(recorded.pop(k), vals)
    def test(k, margin, closed=False):
        r = tests.pop(k)
        match(r, point(margin))
        assert int(r["passed"]) == (margin >= 0 if closed else margin > 0)
    def agree(name, x, y):
        test(name, min(x[1], y[1])-max(x[0], y[0]), True)

    def load(name, folder, tag="bounds"):
        return {r["name"]: unpack(r) for r in source(name, folder, tag)}
    slope = load("amplitude", "258-amplitude")
    phases = load("lattice", "259-single", "constants")
    a = load("gram", "251-gramrate")["a"]
    angles = {r["item"]: (Q(r["lower"]), Q(r["upper"]))
              for r in source("angles", "236-ordinal")}
    pi = Q("3.14159"), Q("3.14160")

    s, c = angles["sine"], angles["cosine"]
    E = slope["Estar"]
    den = minus(add(point(1), c), scale(2, times(c,c)))
    four = take("four", ratio(times(a,pi,s,s), den))
    test("four", four[0]-6)
    cot = {i: phases[f"cot_{i}"] for i in (1,2,3)}
    cot[4] = take("cot4", ratio(minus(times(cot[2],cot[2]),point(1)),scale(2,cot[2])))
    cot.update({-j:scale(-1,x) for j,x in cot.items()})
    costs, gains, gaps = {}, {}, []

    def dot(w,v):
        return add(*(times(r,z) for r,z in zip(w,v)))

    for r in reversed(range(5)):
        stem = f"r{r}_"
        pos = [j for j in range(-r,5-r) if j]
        x = [cot[j] for j in pos]
        h = [add(times(y,y),point(1)) for y in x]
        v = [scale(-l, times(pi,y)) for l,y in zip(pos,h)]
        # Each row sees one numerator gap and one denominator gap.
        w = []
        for j in range(4):
            first, second = j^1, j^2
            delta = ratio(point(1), minus(x[j],x[first]))
            z = minus(delta, ratio(point(1),minus(x[j], x[second])))
            val = take(stem+f"w{j}",z)
            assert val[0]*val[1] > 0
            w.append(val)
        for i, row in enumerate(([point(1)]*4, x, h)):
            gap = take(stem+"ann"+str(i),dot(w,row))
            agree(stem+"zero"+str(i),gap,point(0))
        def term(j,k):
            m = pos[k]-pos[j]
            return scale(m,cot[m])
        rate = minus(add(term(0,1), term(2,3)), add(term(0,2), term(1,3)))
        psi = take(stem+"psi",times(pi,rate))
        n = take(stem+"change", dot(v,w))
        agree(stem+"derivative", n,psi)
        assert psi[0]*psi[1] > 0
        delta = take(stem+"signed", ratio(n,add(*map(absolute,w))))

        price = take(stem+"price", times(scale(Q(1,2),a),absolute(delta)))
        costs[r] = price
        ans = [scale(-1 if z[1]<0 else 1,delta) for z in w]
        y = [minus(c,e) for c,e in zip(v,ans)]
        def sec(i):
            return ratio(minus(y[i+1],y[i]),minus(x[i+1],x[i]))
        q = take(stem+"tilt", ratio(minus(sec(1),sec(0)),minus(x[2],x[0])))
        b = take(stem+"gain",minus(sec(0),times(q,add(x[0],x[1]))))
        z = take(stem+"shift",minus(y[0],add(times(b,x[0]),times(q,h[0]))))
        gains[r] = b
        # Independent Lagrange inversion for the quadratic coefficients.
        coeffs = []
        for j in range(3):
            k, l = (j+1)%3, (j+2)%3
            denom = times(minus(x[j],x[k]), minus(x[j],x[l]))
            u = ratio(y[j],denom)
            coeffs.append((u, times(u,scale(-1,add(x[k],x[l]))), times(u,x[k],x[l])))
        for first, expected in zip(zip(*coeffs), (q,b,add(z,q))):
            actual = add(*first)
            assert max(actual[0],expected[0]) <= min(actual[1],expected[1])
        errors = []
        for j in range(4):
            residual = minus(v[j],add(z,times(x[j],b),times(h[j],q)))
            agree(stem+"row"+str(j),residual,ans[j])
            errors.append(absolute(residual))
        maxerr = tuple(map(max,zip(*errors)))
        fitted = take(stem+"fitted",times(scale(Q(1,2),a),maxerr))
        agree(stem+"fit",fitted,price)
        if details:
            print("263 checked r",r,"price",price)
        if r not in (1,3):
            continue

        test(stem+"moving",absolute(q)[0])
        a0 = scale(Q(1,4),q)
        b0 = scale(2,E)
        radical = root(add(times(b0,b0),times(a0,a0)))
        y0 = take(stem+"y",scale(Q(1,2),add(minus(b0,a0),radical)))
        x0 = take(stem+"x",add(a0,y0))
        test(stem+"straddle",min(y0[0],x0[0],-times(minus(b0,x0),minus(b0,y0))[1]))
        agree(stem+"return",times(y0,x0),times(E,add(x0,y0)))
        for mode in ("offset","scale"):
            key = stem+mode
            force = take(key+"_rate", add(slope[mode],b))
            test(key+"_nonzero",absolute(force)[0])
            test(key+"_magnitude",absolute(force)[0]-5)
            bounds = []
            for dropped in range(4):
                tri = [j for j in range(4) if j != dropped]
                def gap(i,j):
                    if pos[i] == -pos[j]:
                        return point(0)
                    return minus(h[i],h[j])
                i,j,k = tri
                weights = [gap(j,k),gap(k,i),gap(i,j)]
                adjusted = [add(v[l],times(slope[mode],x[l])) for l in tri]
                raw = absolute(dot(weights,adjusted))
                denom = add(*map(absolute,weights))
                lower = take(key+"_drop"+str(dropped),times(scale(Q(1,2),a),ratio(raw,denom)))
                bounds.append(lower[0])
                gaps.append(price[0]-lower[1])
            test(key+"_increase",max(bounds)-price[1])

    for i in (0,1):
        agree(f"tie{i}",costs[i],costs[4-i])
        agree(f"gain{i}",gains[i],gains[4-i])
    test("weak",max(gaps))
    best = take("minimum", tuple(map(min,zip(*costs.values()))))
    test("magnitude",min(best[0]-3,4-best[1]))
    test("leader",min(costs[i][0]-costs[j][1] for i in (0,2,4) for j in (1,3)))
    test("lower",min(best[0],four[0]-best[1]))
    assert not recorded and not tests
    print("263 verified five exceptional labels and 16 triple contrasts")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
