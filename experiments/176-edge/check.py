"""Audit the local edge test. Add --replay to reconstruct all vertices and certify the window."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
S, STEP = 2**512, 2**64
X, Y, C = 2**274, 2**472, 2**184  # in units 2^(-512)
A, B = 1848, 2938
WINDOW = {(1848, 2938): (255, 256), (1849, 2938): (0, 1), (1879, 2939): (103, 104)}


def table(name):
    file = HERE/(name+".csv")
    if name=="sweep165" and not file.exists():
        file = HERE.parent/"165-fold"/"sweep.csv"
    with file.open(newline="") as stream:
        return list(csv.DictReader(stream))


def verify_search(vertices, details):
    probes = [F(r["q"]) for r in table("sweep165") if r["id"] in {"121", "122"}]
    q = F(33425647055, 34359738368)
    assert probes==[q+F(1, 2**26), q-F(1, 2**26)]
    rows = table("search")
    assert len(rows) in (5, 6)
    for i, r in enumerate(rows):
        assert q==F(r["q"]) and 97<=100*q<=98
        bits = int(r["bits"])
        assert bits==(112, 192, 320, 448, 512, 512)[i]
        u, v = int(r["D_units"]), int(r["Dq_units"])
        if details:
            print("Newton", bits, float(q), float(F(u, 4**bits)), float(F(v, 4**bits)))
        if i<len(rows)-1:
            target = F(r["next_q"])
            assert v and not (target*2**bits)%1
            assert -1<=(q-F(u, v)-target)*2**(bits+1)<1
            q = target
    x, y, dx, dy = vertices[A, B]
    r, s, dr, ds = vertices[A, B+1]
    assert (u, v)==(x*s-r*y, dx*s+x*ds-dy*r-y*dr)
    assert not rows[-1]["next_q"]
    return q


def energy(rows, q):
    product = STEP
    peak = tangent = 0
    assert len(rows)==1941
    for t, row in enumerate(rows):
        disk = int(row["disk16"])
        level = int(row["tangent16"])
        assert int(row["tick"])==t and int(row["product64"])==product
        assert 1<=disk<=16*65536 and 0<=level<=2**48
        peak = max(peak, disk)
        tangent = max(tangent, level)
        k = max(6, 3*F(disk, 65536)-6)*F(1, 160)
        ratio = (1+k)/(1-k)
        scale = int(row["factor64"])
        assert k<F(1, 2) and (scale-1)**2<ratio*STEP**2<=scale**2
        if t<1940:
            product = (product*scale+STEP-1)//STEP

    # Check the inequalities used in the energy argument.
    h, d, L, g = F(1, 16), F(1, 40), 216, F(3, 4000)
    max_p = 5+4/h**2
    assert max_p==1029 and 1-d*d*max_p/2>0 and 5-25*d*d/4>4
    assert 2/(4*h)<3**2 and L/(2*d*d)<500**2
    assert (1+g)/d**2<2000 and 4*d*d*L<F(3, 4)**2
    assert 8*F(1, 2**40)+F(1, 2**80)<F(1, 2**16)
    budget = 3*2**160
    propagation = 1940*F(3, 4)
    center = (500+propagation*2000)*budget
    source = propagation*24*65536*budget
    r = F(1, 2**256)
    return {
        "growth": 2**224-product, "disk": 2**20-peak, "tangent": 2**48-tangent,
        "inner_gain": min(q-r-F("0.97281436"), F("0.97281437")-q-r),
        "field": F(X-C, S)-r*65537,
        "weak_control": (center+Y*source-Y)/S,
        "center": (C-center)/S, "derivative": (Y-center-X*source)/S,
    }


def initial(q):
    def pulse(i):
        u = F(2*min(i, 127-i)+1, 128)
        return (10-15*u+6*u*u)*u**3
    profile = [pulse(j) for j in range(128)]
    mean = F(2, 9)*sum(profile)/128
    variance = F(2, 9)*sum(x*x for x in profile)/128-mean*mean

    def round_root(value):
        # Compare to half-integers by squaring.
        z = -S*(1+F(3, 4000))*F(11, 200)*value
        t = z*z/variance
        k = isqrt((4*t)//1)
        a = (k+1)//2
        if z>=0:
            return a
        return -a+int(k%2==1 and k*k==4*t)

    old = []
    base = (S, round_root(-mean), 0, 0)
    for m in range(27):
        if m not in (0, 1, 9, 16, 17, 19):
            old.extend([base]*128)
        else:
            for u in profile:
                old.append((S, round_root((q if m==1 else 1)*u-mean), 0, round_root(u) if m==1 else 0))
    return old, [(S, 0, 0, 0)]*len(old)


def advance(before, current, scale=S):
    unit = scale*scale
    denominator = 8006*unit
    half = denominator//2
    out = []
    for prev, site, left, right in zip(before, current, current[-1:]+current[:-1], current[1:]+current[:1], strict=True):
        u, v, a, b = site
        mix = 10*(u*a+v*b)
        c = 13445*unit-5*(u*u+v*v)
        # One integer division rounds the entire numerator.
        out.append(((c*u+unit*(1280*(left[0]+right[0])-7994*prev[0])+half)//denominator,
                    (c*v+unit*(1280*(left[1]+right[1])-7994*prev[1])+half)//denominator,
                    (c*a-mix*u+unit*(1280*(left[2]+right[2])-7994*prev[2])+half)//denominator,
                    (c*b-mix*v+unit*(1280*(left[3]+right[3])-7994*prev[3])+half)//denominator))
    return out


def reconstruct(q, trace, vertices):
    previous, current = initial(q)
    nodes = {}
    for tick, row in enumerate(trace):
        highest = max(u*u+v*v for u, v, a, b in current)
        top = max(a*a+b*b for u, v, a, b in current)
        for val, cap in ((highest, int(row["disk16"])-1), (top, int(row["tangent16"]))):
            assert (cap-1)*S*S<val*65536<=cap*S*S
        if tick>=1780:
            for j in range(2890, 3011):
                nodes[tick, j] = current[j]
        if tick<1940:
            previous, current = current, advance(previous, current)
    assert all(nodes[k]==v for k, v in vertices.items())
    return nodes


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def rect(v, e, w=None):
    if w is None:
        w = v
    x = [min(v[0], w[0])-e, max(v[0], w[0])+e]
    y = [min(v[1], w[1])-e, max(v[1], w[1])+e]
    return [(a, b) for a in x for b in y]


def values(op, a, b):
    z = [op(p, q) for p in a for q in b]
    return min(z), max(z)


def interpolate(a, b, i, n):
    return tuple((n-i)*a[k]+i*b[k] for k in (0, 1))


def slopes(corners, left, right):
    a, b, c, d = corners
    v = rect((c[0]-a[0], c[1]-a[1]), 2*X)
    w = rect((d[0]-b[0], d[1]-b[1]), 2*X)
    return tuple(x+y for x,y in zip(values(det, v, right), values(det, left, w)))


def bounds(corners, sign, l, h, n=256, depth=0):
    a, b, c, d = corners
    def positions(u, v):
        return rect(interpolate(u, v, l, n), n*X, interpolate(u, v, h, n))
    left, right = positions(a, c), positions(b, d)
    angle = -values(dot, left, right)[1]
    change = min(sign*x for x in slopes(corners, left, right))
    if angle>0 and change>0:
        return F(change, n*S*S), F(angle, n*n*S*S)
    assert depth<20
    return tuple(map(min, bounds(corners, sign, 2*l, l+h, n*2, depth+1),
                     bounds(corners, sign, l+h, 2*h, n*2, depth+1)))


def points(v, t, j):
    return v[t-1,j], v[t-1,j+1], v[t,j], v[t,j+1]


def controls(v):
    left, right = v[A, B], v[A, B+1]
    ul, ur = rect(left, X), rect(right, X)
    q = min(det(a, b) for a in rect(left[2:], Y) for b in ur)
    q += min(det(a, b) for a in ul for b in rect(right[2:], Y))
    center = max(abs(det(a, b)) for a in rect(left, C) for b in rect(right, C))
    pos = slopes(points(v, A, B), ul, ur)
    neg = slopes(points(v, A+1, B), ul, ur)
    assert pos[0]>0>neg[1] and 0<=center*2**257<q
    qhi = max(det(a, b) for a in rect(left[2:], Y) for b in ur)
    qhi += max(det(a, b) for a in ul for b in rect(right[2:], Y))
    data = {
        "Dq": F(q, S*S),
        "residual": F(q-center*2**257, 2**257*S*S),
        "scale_lower": F(q*(pos[1]-neg[0]), -pos[1]*neg[0])-4300,
        "scale_upper": 4500-F(qhi*(pos[0]-neg[1]), -pos[0]*neg[1]),
    }
    for (t, j), (start, end) in WINDOW.items():
        corners = points(v, t, j)
        sign = -1 if t==1849 else 1
        data[f"Dt_{t}"], data[f"opposite_{t}"] = bounds(corners, sign, start, end)
        for tag, i in (("left", start), ("right", end)):
            if i in (0, 256):
                continue
            a, b, c, d = corners
            u = rect(interpolate(a, c, i, 256), X*256)
            w = rect(interpolate(b, d, i, 256), X*256)
            direction = 1 if t==1879 and i==end else -1
            val = min(direction*det(x, y) for x in u for y in w)
            data[f"{tag}_{t}"] = F(val, (S*256)**2)
    return data


def empty(corners, lo, hi, n=256, depth=0):
    # Alternative to rectangular interval subdivision. Bound both quadratics
    # by the hulls of their three Bernstein coefficients on this subinterval.
    if lo==hi:
        return
    a, b, c, d = corners
    u, v = interpolate(a, c, lo, n), interpolate(b, d, lo, n)
    w, z = interpolate(a, c, hi, n), interpolate(b, d, hi, n)
    # Complex error <= sqrt(2) 2^-238 on either endpoint. Exact and
    # approximate norm <=4. Each bilinear form has error <16 * 2^-238.
    err = 2*16*S*X*n*n
    for op in (det, dot):
        values = 2*op(u, v), op(u, z)+op(w, v), 2*op(w, z)
        if min(values)>err or (op==det and max(values)<-err):
            return
    assert depth<20
    empty(corners, lo*2, lo+hi, n*2, depth+1)
    empty(corners, lo+hi, hi*2, n*2, depth+1)


def review(replay, details):
    vertices = {}
    for row in table("nodes"):
        t, j, *v = map(int, row.values())
        assert (t, j) not in vertices
        vertices[t, j] = tuple(v)
    assert set(vertices)=={(t+i, j+k) for t, j in WINDOW for i in (-1, 0) for k in (0, 1)}
    q = verify_search(vertices, details)
    trace = table("trace")
    checks = energy(trace, q) | controls(vertices)
    rows = table("margins")
    assert len(rows)==len(checks) and {r["test"] for r in rows}==checks.keys()
    for r in rows:
        key = r["test"]
        v = checks[key]
        assert v==F(r["slack"]) and int(r["passed"])==1
        assert v>0 or (v==0 and key in {"disk", "growth", "tangent"})
        if details:
            print(key, float(v))
    if replay:
        vertices = reconstruct(q, trace, vertices)
    cells = table("cells")
    assert len(cells)==160
    for t, r in enumerate(cells, 1781):
        extra = sum(i==t for i,j in WINDOW)
        assert tuple(map(int, r.values()))==(t, 120-extra, extra, 0)
        if replay:
            for j in range(2890, 3010):
                v = points(vertices, t, j)
                if (t, j) in WINDOW:
                    l, h = WINDOW[t, j]
                    empty(v, 0, l)
                    empty(v, h, 256)
                else:
                    empty(v, 0, 256)
    print("176 edge and slope checked", "from launch with all cells" if replay else "from saved summaries")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    review("--replay" in sys.argv, "--details" in sys.argv)
