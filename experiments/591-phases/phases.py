"""Ordinary mixed derivatives and exact inversion from receiver intensities."""

import csv
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def indices(order):
    for degree in range(order+1):
        for s in range(degree+1):
            yield s, degree-s


def divide(a, b):
    value, rest = divmod(a, b)
    assert rest == 0
    return value


def mul(a, b, s, t):
    return sum(comb(s, i)*comb(t, j)*a.get((i, j), 0)*b.get((s-i, t-j), 0)
               for i in range(s+1) for j in range(t+1))


def launch(n):
    values = []
    for m in range(8):
        row = []
        for a in range(4):
            b = 1+4*m+a
            x = ((n+2)**(1+b % 5)+3*b*n+5*b*b+a) % 11-5
            row.append(0 if a < 2 and (n < 8 or (m == 0 and n < 16)) else x)
        values.append(row)
    return values


def plane(k, omega):
    x, y = 1, 0
    rows = []
    for _ in range(8):
        rows.append((x, y, -omega*y, omega*x))
        x, y = -k*y, k*x
    return rows


def observe(rows, profile):
    x, y, c = {}, {}, {}
    for s, (u, v, p, q) in enumerate(rows):
        x[s, 0], y[s, 0], x[s, 1], y[s, 1] = u, v, p, q
        c[s, 0] = profile[s] if s < len(profile) else 0
    intensity, output, carrier, sensor = {}, {}, {}, {}
    for t in range(6):
        for s in range(6-t):
            i = intensity[s, t] = mul(x, x, s, t)+mul(y, y, s, t)
            u = output[s, t] = mul(c, c, s, t)
            one = int(s == t == 0)
            carrier[s, t] = one-2*u-16*i
            sensor[s, t] = one-u-2*i
            for a, force in ((x, carrier), (y, carrier), (c, sensor)):
                a[s, t+2] = a.get((s+2, t), 0)+mul(force, a, s, t)
    for s, t in indices(7):
        if s+t > 5:
            output[s, t] = mul(c, c, s, t)
    return output, intensity


def extract(output):
    # The positive square root and the receiver equation recover C and I.
    c = {(0, 0): isqrt(output[0, 0])}
    g = c[0, 0]
    assert g > 0 and g*g == output[0, 0]
    for s, t in indices(7):
        if s+t > 0:
            c[s, t] = divide(output[s, t]-mul(c, c, s, t), 2*g)
    i, f = {}, {}
    for s, t in indices(5):
        b = c[s, t]-mul(output, c, s, t)-c[s, t+2]+c[s+2, t]
        i[s, t] = divide(b-2*mul(c, i, s, t), 2*g)
        f[s, t] = int(s == t == 0)-2*output[s, t]-16*i[s, t]

    def difference(t):
        return divide(i[0, t+2]-i[2, t], 2)-mul(f, i, 0, t)

    r = (difference(2)-f[0, 0]*(i[2, 0]+i[0, 2])
         +f[1, 0]*i[1, 0]-f[0, 1]*i[0, 1])
    rt = (difference(3)-f[0, 1]*(i[2, 0]+i[0, 2])
          -f[0, 0]*(i[2, 1]+i[0, 3])+f[1, 1]*i[1, 0]+f[1, 0]*i[1, 1]
          -f[0, 2]*i[0, 1]-f[0, 1]*i[0, 2])
    return i, f, difference(0), r, rt


def recover(observations):
    i, a, d, r, rt = extract(observations[0])
    _, b, _, rb, rbt = extract(observations[1])
    _, c, _, rc, rct = extract(observations[2])
    df = b[0, 0]-a[0, 0]
    qq = divide(r-rb, 4*df)
    pp = d+qq
    assert rc-r == -4*(c[0, 0]-a[0, 0])*qq
    assert a[1, 0] == b[1, 0] and a[2, 0] == b[2, 0] and a[0, 1] == b[0, 1]
    slope = divide(rbt-rt, df)
    change = (rct-rt-slope*(c[0, 0]-a[0, 0])
              -i[0, 1]*(c[2, 0]-a[2, 0])+4*qq*(c[0, 1]-a[0, 1]))
    qp = divide(divide(change, c[1, 0]-a[1, 0])+2*i[1, 1], 8)
    gram = i[0, 0], divide(i[1, 0], 2), divide(i[0, 1], 2), qq, qp, pp
    return gram, 2*i[2, 2]-i[0, 4]+8*a[0, 0]*pp


def tests():
    for n in range(96):
        rows = launch(n)
        reports = [observe(rows, g)[0] for g in ((1,), (2,), (2, 1, 2))]
        gram, extra = recover(reports)
        if n < 8:
            assert extra == 8*sum(x*x for x in rows[1][2:])
        yield n, *rows[0][:2], *rows[1][:2], *rows[0][2:], *gram


def controls():
    for k in (1, 2, 3):
        for w in (1, 2, 3):
            for g in (1, 2):
                for j in (-1, 0, 1):
                    a, i = observe(plane(k, w), (g, j))
                    b, q = observe(plane(k, -w), (g, j))
                    assert all(i[key] == q[key] for key in i if key[1] < 5)
                    assert all(a[key] == b[key] for key in a if key[1] < 7)
                    yield k, w, g, j, i[0, 5]-q[0, 5], a[0, 7]-b[0, 7]


def save(name, header, rows):
    data = list(rows)
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "n v1 v2 q1 q2 p1 p2 vv vq vp qq qp pp", tests())
    save("controls.csv", "k omega g j carrier5 receiver7", controls())
