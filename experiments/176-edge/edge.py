"""Find and enclose the shared-edge transition of 165. Use python run.py 176."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
N, U, S = 27*128, 1 << 64, 1 << 512
FINAL, RADIUS = 1940, F(1, 1 << 256)
EDGE, BOND = 1848, 2938
# Closed parts of three cells singled out before the search. Times in 1/256 tick.
STRIPS = {(EDGE, BOND): (255, 256, 1),
          (EDGE+1, BOND): (0, 1, -1),
          (1879, 2939): (103, 104, 1)}
CORNERS = sorted({(t-d, j+b) for t, j in STRIPS for d in range(2) for b in range(2)})
XERR, YERR, CERR = S >> 238, S >> 40, S >> 328


def save(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def start():
    path = HERE/"sweep165.csv"
    if not path.is_file():
        path = HERE.parent/"165-fold"/"sweep.csv"
    with path.open(newline="") as f:
        probes = [F(row["q"]) for row in csv.DictReader(f) if row["id"] in ("121", "122")]
    assert len(probes)==2 and probes[0]-probes[1]==F(1, 1 << 25)
    return sum(probes)/2


def launch(q, bits):
    pulses = []
    for j in range(128):
        a = min(2*j+1, 255-2*j)
        pulses.append(a**3*(10*128**2-15*128*a+6*a**2))
    mean = F(sum(pulses), 576)
    var = F(sum(a*a for a in pulses), 576)-mean**2
    scale = 1 << bits
    def nearest(x):
        x *= F(-11*4003*scale, 5*160000)
        square = x*x/var
        i = isqrt(square.numerator//square.denominator)
        d = 4*square-(2*i+1)**2
        return i+(d>=0) if x>=0 else -i-(d>0)
    blocks = {r: [nearest(r*a-mean) for a in pulses] for r in (0, 1, q)}
    old = [a for j in range(27) for a in blocks[q if j==1 else int(j in {0, 9, 16, 17, 19})]]
    tangent = [0]*N
    tangent[128:256] = list(map(nearest, pulses))
    return ([scale]*N, old, [0]*N, tangent), ([scale]*N, [0]*N, [0]*N, [0]*N)


def layers(q, bits, end):
    old, now = launch(q, bits)
    shift = 2*bits
    for tick in range(end+1):
        yield tick, now
        if tick==end:
            break
        a, b, c, d = old
        u, v, z, w = now
        real, imag, dx, dy = [0]*N, [0]*N, [0]*N, [0]*N
        for i in range(N):
            j = i+1 if i+1<N else 0
            r, s, x, y = u[i], v[i], z[i], w[i]
            l = -5*(r*r+s*s)
            m = -10*(r*x+s*y)
            R = 13445*r+1280*(u[i-1]+u[j])-7994*a[i]
            I = 13445*s+1280*(v[i-1]+v[j])-7994*b[i]
            X = 13445*x+1280*(z[i-1]+z[j])-7994*c[i]
            Y = 13445*y+1280*(w[i-1]+w[j])-7994*d[i]
            real[i] = (R+4003+((l*r) >> shift))//8006
            imag[i] = (I+4003+((l*s) >> shift))//8006
            dx[i] = (X+4003+((l*x+m*r) >> shift))//8006
            dy[i] = (Y+4003+((l*y+m*s) >> shift))//8006
        old, now = now, (real, imag, dx, dy)


def newton(rows, q, bits, a, b, update):
    d = a[0]*b[1]-a[1]*b[0]
    slope = a[2]*b[1]+a[0]*b[3]-a[1]*b[2]-a[3]*b[0]
    target = ""
    if update and slope:
        z = ((q-F(d, slope))*(1 << bits)+F(1, 2))//1
        target = F(z, 1 << bits)
    rows.append((bits, q, d, slope, target))
    save("search", "bits q D_units Dq_units next_q", rows)
    if update:
        if not target or not F(97, 100)<=target<=F(98, 100):
            raise ArithmeticError("Newton search stopped")
        return target


def envelope(t, layer, product):
    peak = max(x*x+y*y for x,y in zip(*layer[:2]))
    tangent = max(x*x+y*y for x,y in zip(*layer[2:]))
    cap = 1-((-peak) >> (1024-16))
    tangent_cap = -((-tangent) >> (1024-16))
    b = max(6 << 16, 3*cap-(6 << 16))
    assert b<160 << 16
    n, d = (160 << 16)+b, (160 << 16)-b
    factor = isqrt((n*U**2-1)//d)+1
    after = -((-product*factor) >> 64) if t<FINAL else product
    return (t, cap, tangent_cap, factor, product), after


def energy(q, trace):
    sigma = F(1, S)
    C = 1 << 160
    def estimate(source):
        return 3*C*(500*sigma+1455*(2000*sigma+source))
    return {
        "inner_gain": min(q-F(97281436, 10**8), F(97281437, 10**8)-q)-RADIUS,
        "disk": (16 << 16)-max(r[1] for r in trace),
        "tangent": (1 << 48)-max(r[2] for r in trace),
        "growth": C*U-trace[-1][-1],
        "center": F(CERR, S)-estimate(0),
        "field": F(XERR-CERR, S)-RADIUS*((1 << 16)+1),
        "derivative": F(YERR, S)-estimate(24*F(XERR, S)*(1 << 16)),
        "weak_control": estimate(24*F(YERR, S)*(1 << 16))-F(YERR, S),
    }


def box(v, error=XERR):
    return [(x-error, x+error) for x in v[:2]]


def span(a, b, lo, hi, n):
    # Linear interpolation on the closed time interval [lo/n, hi/n].
    return [(min((n-lo)*x+lo*u, (n-hi)*x+hi*u),
             max((n-lo)*y+lo*v, (n-hi)*y+hi*v))
            for (x, y), (u, v) in zip(a, b)]


def minus(a, b):
    return [(x-v, y-u) for (x, y), (u, v) in zip(a, b)]


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def product(a, b):
    x, y = a
    z, w = b
    terms = x*z, x*w, y*z, y*w
    return min(terms), max(terms)


def dot(a, b):
    return plus(product(a[0], b[0]), product(a[1], b[1]))


def det(a, b):
    return dot(a, (b[1], (-b[0][1], -b[0][0])))


def segments(cell, lo, hi, n=256):
    a, b, c, d = cell
    return span(a, c, lo, hi, n), span(b, d, lo, hi, n)


def exclude(cell, lo, hi, n=256, depth=0):
    if lo==hi:
        return True
    a, b = segments(cell, lo, hi, n)
    for (x, y), (z, w) in zip(a, b):
        if min(x, z)>0 or max(y, w)<0:
            return True
    low, high = det(a, b)
    if low>0 or high<0 or dot(a, b)[0]>0:
        return True
    return (depth<20 and exclude(cell, 2*lo, lo+hi, 2*n, depth+1)
            and exclude(cell, lo+hi, 2*hi, 2*n, depth+1))


def dt(cell, a, b):
    p, q, r, s = cell
    return plus(det(minus(r, p), b), det(a, minus(s, q)))


def strip(cell, lo, hi, orientation, n=256, depth=0):
    a, b = segments(cell, lo, hi, n)
    slopes = dt(cell, a, b)
    along = slopes[0] if orientation==1 else -slopes[1]
    opposite = -dot(a, b)[1]
    if depth==20 or min(along, opposite)>0:
        return F(along, S*S*n), F(opposite, S*S*n*n)
    left = strip(cell, 2*lo, lo+hi, orientation, 2*n, depth+1)
    right = strip(cell, lo+hi, 2*hi, orientation, 2*n, depth+1)
    return tuple(map(min, left, right))


def make_cell(nodes, t, j):
    return [box(nodes[u, k]) for u in (t-1, t) for k in (j, j+1)]


def edge_bounds(nodes):
    a, b = nodes[EDGE, BOND], nodes[EDGE, BOND+1]
    qa, qb = box(a[2:], YERR), box(b[2:], YERR)
    center = max(map(abs, det(box(a, CERR), box(b, CERR))))
    x, y = box(a), box(b)
    dq = plus(det(qa, y), det(x, qb))
    before, after = (dt(make_cell(nodes, t, BOND), x, y) for t in (EDGE, EDGE+1))
    margins = {"Dq": F(dq[0], S*S),
               "residual": (RADIUS*dq[0]/2-center)/(S*S)}
    if before[0]>0 and after[1]<0 and dq[0]>0:
        low = F(dq[0], before[1])-F(dq[0], after[0])
        high = F(dq[1], before[0])-F(dq[1], after[1])
        margins.update(scale_lower=low-4300, scale_upper=4500-high)
    else:
        margins.update(scale_lower=0, scale_upper=0)
    for (t, j), (lo, hi, orient) in STRIPS.items():
        cell = make_cell(nodes, t, j)
        along, opposite = strip(cell, lo, hi, orient)
        margins[f"Dt_{t}"] = along
        margins[f"opposite_{t}"] = opposite
        if lo:
            margins[f"left_{t}"] = F(-det(*segments(cell, lo, lo))[1], (256*S)**2)
        if hi<256:
            end = det(*segments(cell, hi, hi))
            margins[f"right_{t}"] = F(end[0] if orient==1 else -end[1], (256*S)**2)
    return margins


def counts(nodes):
    for t in range(1781, FINAL+1):
        ordinary = special = unresolved = 0
        for j in range(2890, 3010):
            cell = make_cell(nodes, t, j)
            if (t, j) in STRIPS:
                lo, hi, _ = STRIPS[t, j]
                ok = exclude(cell, 0, lo) and exclude(cell, hi, 256)
                special += int(ok)
            else:
                ok = exclude(cell, 0, 256)
                ordinary += int(ok)
            unresolved += int(not ok)
        yield t, ordinary, special, unresolved


def main():
    search = []
    q = start()
    for bits in (112, 192, 320, 448):
        for tick, layer in layers(q, bits, EDGE):
            pass
        a, b = (tuple(x[i] for x in layer) for i in (BOND, BOND+1))
        q = newton(search, q, bits, a, b, True)
    for attempt in range(2):
        nodes, trace = {}, []
        growth = U
        for t, row in layers(q, 512, FINAL):
            record, growth = envelope(t, row, growth)
            trace.append(record)
            if t>=1780:
                for j in range(2890, 3011):
                    nodes[t, j] = tuple(x[j] for x in row)
        margins = energy(q, trace) | edge_bounds(nodes)
        retry = attempt==0 and margins["residual"]<=0
        q_next = newton(search, q, 512, nodes[EDGE, BOND], nodes[EDGE, BOND+1], retry)
        if not retry:
            break
        q = q_next
    save("trace", "tick disk16 tangent16 factor64 product64", trace)
    save("nodes", "tick site re im dx dy", ((*c, *nodes[c]) for c in CORNERS))
    save("cells", "tick empty remainder unresolved", counts(nodes))
    inclusive = {"disk", "tangent", "growth"}
    save("margins", "test slack passed",
         ((k, v, int(v>=0 if k in inclusive else v>0)) for k, v in margins.items()))


if __name__=="__main__":
    main()
