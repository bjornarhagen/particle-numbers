"""Choose an integer wait to send a count in two unaltered heights."""

import csv
from decimal import Decimal as D, getcontext
from math import floor
from pathlib import Path

getcontext().prec = 145
HERE = Path(__file__).resolve().parent
R = D("2.5")
A = 40000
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
        return (-1)**case*D(".025")*trig(2*z/R, 1)
    return (-1)**(case-3)*D(".2")*trig(z/R, 0)


def sample(case, n, i, bias):
    k = n/R
    z = PI*(D(i)-D(n)/2)/k
    y = z-delta(case, z)/k
    assert abs(y) < D(".53")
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


def temporary_read(b0, b2, bit, exact_center=False):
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


def threshold(q):
    p, j = divmod(q, A)
    return p+D(".16")*(1+(j >= A//2))+D(".52")*j/A


def assigned(n):
    lo, hi = 1, n
    while lo+1 < hi:
        q = (lo+hi)//2
        if q*threshold(q) <= n:
            lo = q
        else:
            hi = q
    return lo


def endpoints(b0, b):
    X = PI*R/(2*(b0/b).ln())
    lo, hi = 1, 2*A*floor(X+1)
    while lo+1 < hi:
        q = (lo+hi)//2
        if positive(X-threshold(q)):
            lo = q
        else:
            hi = q
    matches = []
    for q in range(lo-2, lo+2):
        N = cut(q*X+D(".5"))
        if N < 10**7 or not positive(D(".075")-abs(q*X-N)):
            continue
        if q*threshold(q) <= N < (q+1)*threshold(q+1):
            index = cut(D(N+1)/2-2*N*(b0/F).ln()/(PI*R))
            matches.append((q, N, index))
    assert len(matches) == 1
    return matches[0]


def tests():
    for n in (10**7, 10**7+1, 10342399, 10342400, 10942799, 10942800, 102334155):
        eps = D(".9")/(D(n).sqrt()*n)
        for case in range(5):
            for a in (-119, 0, 19):
                i = cut(D(n+1)/2+n*a/(R*1000*PI)) if a else n//2
                for sign in (-1, 1):
                    b0 = sample(case, n, i, sign*eps)
                    b1 = sample(case, n, i+1, -sign*eps)
                    j = choose(b0, b1)
                    m = wait(j)
                    temp = sample(case, n, i+m, -sign*eps)
                    _, pilot, _ = temporary_read(b0, temp, j % 2)
                    q = assigned(pilot)
                    assert q > m
                    b = sample(case, n, i+q, -sign*eps)
                    yield (n, case, a, sign, i, m, pilot, q, *show(b0, b1, temp, b),
                           *endpoints(b0, b))


def controls():
    for p in (16, 18, 20, 32):
        b = F*(-PI*R/(2*p)).exp()
        for target in (p*A-1, p*A):
            n = p*target
            b1 = F*(-PI*R/(2*n)).exp()
            j = choose(F, b1)
            m = wait(j)
            temp = F*(-PI*R*m/(2*n)).exp()
            _, pilot, _ = temporary_read(F, temp, j % 2, exact_center=True)
            q = floor(D(A*pilot).sqrt())
            assert q == target and q*q <= A*pilot < (q+1)**2
            assert q > m
            yield (p, n, m, pilot, q, *show(F, b1, temp, b))


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    rows = list(tests())
    write("tests.csv", "n case a sign i m pilot q b0 b1 temp b wait count index", rows)
    print("wrong pilot, wait, count, index",
          [sum(r[i] != r[j] for r in rows) for i, j in ((0, 6), (7, 12), (0, 13), (4, 14))])
    extra = list(controls())
    write("controls.csv", "p n m pilot q b0 b1 temp b", extra)
    print("matched pairs", sum(a[5] == c[5] and a[8] == c[8] and a[1] != c[1]
                               for a, c in zip(extra[::2], extra[1::2])))
