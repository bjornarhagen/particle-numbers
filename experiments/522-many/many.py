"""Separate the two genuine return counts with an early third measurement."""

import csv
from decimal import Decimal as D, getcontext
from math import floor, isqrt
from pathlib import Path

getcontext().prec = 115
HERE = Path(__file__).resolve().parent
R = D("2.5")
COEFF = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
         316385, 135028, -56896, -266555, 37618, 84503)
GUARD = D("1e-55")


def arc(d):
    return sum(D((-1)**j)/((2*j+1)*d**(2*j+1)) for j in range(86))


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
    assert abs(x) < 1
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
    assert abs(y) < D(".065")
    return F*(-y/2).exp()+bias



SIGNS = ((-1, 1, -1), (1, -1, 1), (-1, 1, 1), (1, -1, -1))


def count(r, x):
    first = max(10**7, -cut(-R*(r-D(".382"))))
    last = cut(R*(r+D(".382")))
    valid = []
    for N in range(first, last+1):
        u = max(D(0), abs(r-N/R)-D(".132"))
        z = r*x/PI+D(N % 2)/2
        phase = PI*abs(z-cut(z+D(".5")))
        if positive(T/4-2*(D(".25")+u)**2+D(".002")-phase):
            valid.append(N)
    assert len(valid) == 1
    return valid[0]


def display(*values):
    return tuple(cut(b*10**40) for b in values)


def tests():
    for n in (10**7, 10**7+1, 102334155, 1134903170):
        noise = D(".9")/(D(n).sqrt()*n)
        for case in range(5):
            j = n//2+2-int(case == 4 and n % 2 == 0)
            for index, signs in enumerate(SIGNS):
                b0 = sample(case, n, j, noise*signs[0])
                m = cut(20*(PI/(1-b0/F)).sqrt())
                q = isqrt(m)
                H = isqrt(m*362**2)//1000
                for e1, e2 in ((H, H), (H, -H), (-H, H), (-H, -H), (0, 0)):
                    b1 = sample(case, n, j+q+e1, noise*signs[1])
                    b2 = sample(case, n, j+m+e1+e2, noise*signs[2])
                    left, right = (b0/b1).ln(), (b1/b2).ln()
                    assert left > D("1e-7") and right > D("1e-4")
                    ratio = left/right
                    near = (m-q)*ratio
                    a = cut(near+D(".5"))
                    far = a/ratio
                    b = cut(far+D(".5"))
                    first = cut((near-q-e1)*10**9)
                    second = cut((far-(m-q)-e2)*10**9)
                    r = PI*(a+b)/(2*(left+right))
                    answer = count(r, 2*(F/b0).ln())
                    yield (n, case, index, m, q, e1, e2, *display(b0, b1, b2),
                           first, second, a-q, b-(m-q), answer)


def controls():
    root = D(3).sqrt()
    for t in (74, 100, 1000, 10000, 100000):
        u = cut(root*t-D(".5"))
        A = 2*t+u
        m = A*(2*t+1)+1
        q = t+u+1
        blocks = ((2*m+1)**2+640*(A+1))//(1280*(A+1))
        n, N = 2*A*blocks, 2*(A+1)*blocks
        k, K = n/R, N/R
        assert n >= 10**7 and q*q <= m < (q+1)**2
        assert positive((root-1)*D(m).sqrt()/2-t)
        assert (q+t-1, m-q-t) == (A, 2*A*t)
        assert (q+t, m-q+t) == (A+1, 2*(A+1)*t)
        amp = 2*PI/(A+1)
        assert amp < D(".023")
        heights = []
        for j in (0, 1, 2*t+1):
            z = PI*(2+j*(A+1))/K
            assert z+T+2/k < 4
            assert abs(k*z+amp-PI*(2+j*A)) < GUARD
            heights.append(F*(-z/2).exp())
        beta = PI*z*z/((A+1)*R**2*(k-D(".25")))
        cost = N*D(N).sqrt()*(2/k**2+beta/2)
        ratio = t/D(m).sqrt()
        selected = cut(20*(PI/(1-heights[0]/F)).sqrt())
        shared = int(selected == m and positive(1-cost))
        yield (t, n, N, m, q, selected, *display(*heights),
               cut(ratio*10**9), -cut(-cost*10**9), shared)


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    data = list(tests())
    write("tests.csv", "n case pattern m q e1 e2 b0 b1 b2 first second d1 d2 answer", data)
    print("misses", sum(r[5:7] != r[12:14] or r[0] != r[14] for r in data))
    print("smallest and largest tested limits", min(abs(r[5]) for r in data if r[5]),
          max(abs(r[5]) for r in data))
    print("largest rounded errors (billionths)", [max(abs(r[i]) for r in data)
                                                  for i in (10, 11)])
    extra = list(controls())
    write("controls.csv", "t n N m q actual b0 b1 b2 ratio cost shared", extra)
    print("shared", sum(r[-1] for r in extra), "highest cost in billionths",
          max(r[-2] for r in extra))
