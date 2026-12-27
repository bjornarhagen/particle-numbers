"""Select between two adjacent starts by an inferred peak index."""

import csv
from decimal import Decimal as D, getcontext
from math import floor
from pathlib import Path

getcontext().prec = 145
HERE = Path(__file__).resolve().parent
R = D("2.5")
COEFF = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
         316385, 135028, -56896, -266555, 37618, 84503)
GUARD = D("1e-55")


def arc(d):
    return sum(D((-1)**j)/((2*j+1)*d**(2*j+1)) for j in range(110))


PI = 16*arc(5)-4*arc(239)
T = 5*PI/4
F = (-T/2).exp()


def cut(x):
    i = floor(x)
    assert x-i > GUARD and i+1-x > GUARD
    return i


def positive(x):
    assert abs(x) > GUARD
    return x > 0


def trig(x, sine):
    assert abs(x) < D("5.1")
    z = val = x if sine else D(1)
    for i in range(2+sine, 192, 2):
        z *= -x*x/(i*(i-1))
        val += z
    return val


def delta(case, z):
    if case == 0:
        return D(0)
    if case <= 2:
        return (-1)**case*D(".26")*trig(2*z/R, 1)
    total = sum((-1)**j*a*trig((2*j+1)*z/R, 0)/(2*j+1)
                for j, a in enumerate(COEFF))
    return (-1)**(case-3)*total/D(1600000000)


def sample(case, n, i, bias):
    k = n/R
    z = PI*(D(i)-D(n)/2)/k
    y = z-delta(case, z)/k
    assert abs(y) < D(".55")
    return F*(-y/2).exp()+bias


LAMBDA = D("1.2772585")


def edge(j):
    return 2010*3**j-10


def wait(j):
    return 330*2010*3**j


def choose(b0, b1):
    p = (PI/(2*(b0/b1).ln())).sqrt()
    j = 0
    while positive(p-edge(j+1)):
        j += 1
    return j


def read(b, far):
    x = 2*(F/b).ln()
    gap = 2*(b/far).ln()
    assert positive(x+D(".12")) and positive(D(".02")-x)
    labels = []
    h = 0
    while True:
        r = PI*wait(h)/gap
        if positive(edge(h)-2-r.sqrt()):
            break
        if positive(edge(h+1)+2-r.sqrt()):
            w, cap = (D(".31"), D(".92")) if h else (D(".35"), D(".99"))
            first = max(10**7, -cut(R*(w-r)))
            last = cut(R*(r+w))
            for N in range(first, last+1):
                z = r*x/PI+D(N)/2
                I = cut(z+D(".5"))
                if positive(cap-PI*abs(z-I)-LAMBDA*abs(r-N/R)):
                    labels.append((h, N, I))
        h += 1
    assert len(labels) in (1, 2)
    if len(labels) == 2:
        assert labels[0][0]+1 == labels[1][0]
    winner = labels[0] if labels[-1][2] % 2 else labels[-1]
    return len(labels), winner


def show(*heights):
    return tuple(cut(h*10**30) for h in heights)


def camera(j, starts, ends):
    counts, answers = zip(*(read(*pair) for pair in zip(starts, ends)))
    decisions = [row[0] for row in answers]
    i = decisions.index(j)
    chosen = starts[i], ends[i]
    return (*counts, *decisions, i, *show(*chosen), *read(*chosen)[1])


def tests():
    for n in (10**7, 10**7+1, 90601000, 817216000, 102334155):
        eps = D(".9")/(D(n).sqrt()*n)
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = cut(D(n+1)/2+n*a/(R*1000*PI)) if a else n//2
                for sign in (-1, 1):
                    starts = [sample(case, n, H+l, sign*eps*(-1)**l) for l in (0, 1)]
                    j = choose(*starts)
                    m = wait(j)
                    ends = [sample(case, n, H+l+m, -sign*eps*(-1)**l) for l in (0, 1)]
                    yield (n, case, a, sign, H, j, m, *camera(j, starts, ends))


def controls():
    for g in (0, 1, 2, 5, 10):
        p = 50*3**g
        for a in (0, 1):
            for j in (g, g+1):
                n = p*wait(j)
                H = n//2+a*3**(j-g)
                starts = [sample(0, n, H+l, 0) for l in (0, 1)]
                assert j == choose(*starts)
                m = wait(j)
                ends = [sample(0, n, H+l+m, 0) for l in (0, 1)]
                yield (g, a, n, H, j, m, *camera(j, starts, ends))


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    rows = list(tests())
    cols = "H j m c0 c1 d0 d1 i b far decoded count index"
    write("tests.csv", "n case a sign "+cols, rows)
    print("wrong label, count, index", [sum(r[i] != r[j] for r in rows)
                                        for i, j in ((5, 14), (0, 15))],
          sum(r[4]+r[11] != r[16] for r in rows))
    print("boundary switches", sum(a[5] != b[5] for a, b in zip(rows[::2], rows[1::2])
                                   if a[0] in (90601000, 817216000)))
    print("later starts", sum(r[11] for r in rows))
    extra = list(controls())
    write("controls.csv", "g a n "+cols, extra)
    print("controls correct", sum(r[-3:] == (r[4], r[2], r[3]+r[10]) for r in extra))
