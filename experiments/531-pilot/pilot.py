"""One bit records the parity of the chosen wait bin."""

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
    assert abs(x) < D("1.2")
    z = val = x if sine else D(1)
    for i in range(2+sine, 102, 2):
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
    assert abs(y) < D(".121")
    return F*(-y/2).exp()+bias


def edge(j):
    return D(2000*9**j)/8**j


def wait(j):
    return (60000*9**j)//8**j+1500


def choose(b0, b1):
    p = (PI/(2*(b0/b1).ln())).sqrt()
    j = 0
    while positive(p-edge(j+1)):
        j += 1
    return j


def read(b0, b2, bit, exact_center=False):
    x = 2*(F/b0).ln()
    delta = 2*(b0/b2).ln()
    assert positive(x+D(".12")) and positive(D(".02")-x)
    ids = []
    j = bit
    while True:
        s = PI*wait(j)/delta
        if positive(edge(j)-2-s.sqrt()):
            break
        if positive(edge(j+1)+2-s.sqrt()):
            ids.append(j)
        j += 2
    assert len(ids) == 1
    j = ids[0]
    s = PI*wait(j)/delta
    if exact_center:
        # The controls have x=0 and exact integral R*s from the gap identity.
        assert x == 0 and abs(R*s-round(R*s)) < GUARD
        trials = [int(round(R*s))]
    else:
        left = max(10**7, -cut(1-R*s))
        right = cut(R*s+1)
        trials = range(left, right+1)
    valid = []
    for N in trials:
        z = s*x/PI+D(N % 2)/2
        distance = PI*abs(z-cut(z+D(".5")))
        if positive(PI/4+D(".236")-distance-D("1.18")*abs(s-N/R)):
            valid.append(N)
    assert len(valid) == 1
    n = valid[0]
    return j, n, cut(D(n)/2+n*x/(R*PI)+D(".5"))


def show(*heights):
    return tuple(cut(h*10**30) for h in heights)


def tests():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        eps = D(".9")/(D(n).sqrt()*n)
        k = n/R
        for case in range(5):
            for a in (-119, -60, 0, 19):
                i = cut(D(n)/2+k*a/(1000*PI)+D(".5")) if a else n//2
                for sign in (-1, 1):
                    b0 = sample(case, n, i, sign*eps)
                    b1 = sample(case, n, i+1, -sign*eps)
                    j = choose(b0, b1)
                    m = wait(j)
                    b2 = sample(case, n, i+m, sign*eps)
                    bit = j % 2
                    yield (n, case, a, sign, i, j, m, *show(b0, b1, b2), bit,
                           *read(b0, b2, bit))


def controls():
    for pair in (0, 1, 2, 4, 6, 10, 20, 40):
        p = 2*((96*9**pair)//8**pair)
        b2 = F*(-PI*R/(2*p)).exp()
        for j in (pair, pair+1):
            m = wait(j)
            n = p*m
            b1 = F*(-PI*R/(2*n)).exp()
            assert choose(F, b1) == j
            bit = j % 2
            yield (pair, n, j, m, *show(F, b1, b2), bit,
                   *read(F, b2, bit, exact_center=True))


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    data = list(tests())
    write("tests.csv", "n case a sign i j m b0 b1 b2 bit decoded_j count index", data)
    print("wrong bin, count, index", [sum(r[i] != r[j] for r in data)
                                      for i, j in ((5, 11), (0, 12), (4, 13))])
    print("bin changes at 12656250", sum(a[5] != b[5] for a, b in zip(data[::2], data[1::2])
                                          if a[0] == 12656250))
    extra = list(controls())
    write("controls.csv", "pair n j m b0 b1 b2 bit decoded_j count index", extra)
    print("control misses", sum(t[-3:] != (t[2], t[1], t[1]//2) for t in extra))
