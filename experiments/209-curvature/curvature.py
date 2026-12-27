"""One-sided winding obstruction and geometric excursions for the 156 wave."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
B = F(11, 4)
WIDTH = 2**64


def read(name):
    path = HERE/(name+".csv")
    if not path.is_file():
        folder = "183-slips" if name == "nodes" else "196-cap"
        path = HERE.parent/folder/(name+".csv")
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as destination:
        out = csv.writer(destination, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def interval(x):
    return (x, x) if isinstance(x, (int, F)) else x


def product(a, b):
    values = [x*y for x in interval(a) for y in interval(b)]
    return min(values), max(values)


def plus(a, b):
    (x, y), (u, v) = interval(a), interval(b)
    return x+u, y+v


def reciprocal(pair):
    low, high = pair
    assert not low <= 0 <= high
    return F(1, high), F(1, low)


def radical(pair):
    unit = 2**48
    low, high = pair
    a, b = (isqrt(q*unit**2//1) for q in pair)
    return F(a, unit), F(b+int(F(b, unit)**2 < high), unit)


def inputs():
    def mapping(tag, key):
        return {r[key]: (F(r["lower"]), F(r["upper"])) for r in read(tag)}
    data = mapping("constants", "item")
    node = mapping("nodes", "test")
    assert node["slope"] == data["s"] and node["velocity"] == data["real_time"]
    return data["s"], data["d"], node["velocity"], node["curvature"]


def ray(slabs):
    points = [r for r in read("ray") if int(r["slabs"]) == slabs]
    assert len(points) == 77*slabs
    total = (F(0), F(0))
    for j, row in enumerate(points):
        assert divmod(j, slabs) == (int(row["step"])-1, int(row["index"]))
        assert F(row["center"]) == F(2*j+1, 32*slabs)
        width = F(row["error"])
        assert width > 0
        x, y = (F(int(row[q]), 2**40) for q in ("real40", "imag40"))
        total = plus(total, product((x-width, x+width), (y-width, y+width)))
    return product(total, -F(1, 8*slabs))


def coefficients(slabs, edges):
    s, d, v, k = inputs()
    assert s[0] > 0 and d[0] > 0 and v[1] < 0 and k[1] < 0
    delta = F("4.8707084492")-F(77, 16)
    tail = F(10*22, 7*edges)*delta**2
    integral = ray(slabs)
    p = plus(integral, (-tail, tail))
    assert p[1] < 0
    a = product(plus(k, product(F(-1, 2), product(s, p))), product(-1, reciprocal(v)))
    c = product(product(F(-1, 2), p), reciprocal(v))
    ratio = plus(product(product(2, k), reciprocal(p)), product(-1, s))
    root = radical(plus(product(ratio, ratio), product(s, s)))
    cap = product(plus(ratio, root), reciprocal(d))
    return dict(partial=integral, tail=(-tail, tail), P=p, a=a, c=c, r=ratio, root=root, threshold=cap)


def score(test, a, ratio, n, j, z, pair, direction):
    # The comparisons are exact. Record the 64-bit outward bounds and check the signs again.
    lo, hi = interval(pair)
    sign = int(lo > 0)-int(hi < 0)
    low, high = F((lo*WIDTH)//1, WIDTH), -F((-hi*WIDTH)//1, WIDTH)
    assert sign == int(low > 0)-int(high < 0)
    verdict = "open" if not sign else "pass" if sign == direction else "opposite"
    return test, a, ratio, n, j, z, low, high, direction, verdict


def controls(parameters):
    s, d, v, k = inputs()
    a, c, r = (parameters[j] for j in ("a", "c", "r"))
    assert c[1] < 0 and a[1] < 0 and r[0] > 0

    def D(peak):
        m0, m1 = product(peak, d)
        assert m0 > s[1]
        # Increasing in M and decreasing in s.
        return ((m0*m0-s[1]**2)/(2*m0), (m1*m1-s[0]**2)/(2*m1))

    for cap in [1, 2, F(5, 2), 3]:
        yield score("cap", cap, 0, 0, 0, 0, plus(D(cap), product(-1, r)), 1 if cap > 2 else -1)
    depth = D(B)
    for scale in (2, 4, 16, 64):
        factor = F(scale-2, scale)
        margin = plus(product(factor, depth), product(-1, r))
        yield score("separation", B, scale, 0, 0, 0, margin, 1)
    yield score("zero_conversion", 0, 0, 0, 0, 0, product(k, product(-1, reciprocal(v))), -1)

    m = product(d, B)
    # The ideal g has slopes s−M and s+M, with the first slope at zero.
    assert m[0] > s[1] > 0
    for scale in (2, 64):
        for n in (0, 1, 3, 10):
            origin, total, z = 1, 1, 0
            reach = (origin, origin)
            alternating = 0
            for j in range(1, 2*n+2):
                left, z = z, scale**(j-1)
                length = z-left
                # The two sides of the lobe have widths in the ratio
                # (M+s):(M−s) or its inverse. Check both extreme data.
                for strength in m:
                    for slope in s:
                        p, q = slope+strength, strength-slope
                        left_width = F(length, 2*strength)*(p if j%2 else q)
                        assert 0 < left_width < length
                        y = left_width*(-q if j%2 else p)
                        assert y+(length-left_width)*(p if j%2 else -q) == 0
                        assert abs(y) == length*(strength**2-slope**2)/(2*strength)
                sign = (-1)**j
                alternating += sign*length**2
                area = product(F(alternating, 2), depth)
                assert sign*alternating >= F(scale-2, scale)*z*z
                root_time = product(c, plus(product(F(z*z, 2), r), area))
                # (-1)^j times [r+(-1)^j D × coefficient] should be positive.
                worst = plus(product(sign, r), product(F(scale-2, scale), depth))
                yield score("area", B, scale, n, j, z, area, sign)
                yield score("time", B, scale, n, j, z, root_time, -sign)
                yield score("worst", B, scale, n, j, z, worst, 1)
                event = -1 if j%2 else 1
                total += 2*event
                if root_time[1] < 0:
                    reach = plus(reach, 2*event)
                elif root_time[0] <= 0:
                    reach = plus(reach, (min(0, 2*event), max(0, 2*event)))
            assert total == -1 and reach[1] <= 2*n+1
            yield score("after_center", B, scale, n, 0, 0, reach, 1)
            yield score("final", B, scale, n, 0, 0, total, -1)


def run():
    tables = {(j, k): coefficients(j, k) for j in (1, 8) for k in (1, 2)}
    save("bounds", "pieces edges quantity lower upper",
         ((j, k, key, *pair) for (j, k), value in tables.items() for key, pair in value.items()))
    save("controls", "test cap ratio n j z lower upper wanted result", controls(tables[8, 2]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
