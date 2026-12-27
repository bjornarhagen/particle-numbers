"""Compute the two saved reports and reconstruct the count at a variable stride."""

import csv
from decimal import Decimal as D, getcontext
from math import floor
from pathlib import Path

getcontext().prec = 115
HERE = Path(__file__).resolve().parent
R = D("2.5")
K = D(4000000)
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


def stride(b, g4):
    ratio = PI/(K*(1-b/F))
    assert D(".99") < ratio < 10001
    if g4 == 0:
        return 40000
    return cut(40000*ratio.sqrt().sqrt()**g4)


def read(m, b, later):
    x = -2*(b/F).ln()
    dx = -2*(later/b).ln()
    assert D("1e-5") < dx < D(".065")
    r = PI*m/dx
    first = max(10**7, -cut(-R*(r-D(".382"))))
    last = cut(R*(r+D(".382")))
    valid, distance = [], []
    for N in range(first, last+1):
        u = max(D(0), abs(r-N/R)-D(".132"))
        z = r*x/PI+D(N % 2)/2
        phase = PI*abs(z-cut(z+D(".5")))
        bound = T/4-2*(D(".25")+u)**2+D(".002")
        if positive(bound-phase):
            valid.append(N)
        distance.append((phase, N))
    assert len(valid) == 1 and 1 <= len(distance) <= 2
    if len(distance) == 2:
        assert abs(distance[1][0]-distance[0][0]) > GUARD
    return first, last, valid[0], cut(R*r+D(".5")), min(distance)[1], PI*R*(m+1)/dx


def display(x):
    return cut(x*10**30)


def tests():
    for n in (10**7, 10**7+1, 10**10, 10**10+1):
        for g4 in (0, 2, 4):
            eps = (D(n)/10**7).sqrt().sqrt()**g4*D(10**7).sqrt()/n**2
            for case in range(5):
                j = n//2+2-int(case == 4 and n % 2 == 0)
                for sign in (-1, 1):
                    bias = sign*D(".9")*eps
                    b = sample(case, n, j, bias)
                    m = stride(b, g4)
                    later = sample(case, n, j+m, -bias)
                    answers = read(m, b, later)
                    yield (n, g4, case, sign, j, m, display(b), display(later), *answers[:5])


def controls():
    for p in (1, 2, 10):
        n = 10**7*p**4
        k = n/R
        for g4 in (2, 3, 4):
            for xi in (-1, 0, 1):
                b = F*(1-PI/k+D(xi)/k**2)
                # For xi=0 the quantity inside floor is exactly 40000*p^g4.
                m = stride(b, g4) if xi else 40000*p**g4
                later = F*(-PI*(m+2)/(2*k)).exp()
                answers = read(m, b, later)
                gap = cut(abs(answers[-1]-n))
                yield n, g4, xi, m, display(b), display(later), answers[2], gap


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    data = list(tests())
    write("tests.csv", "n g4 case sign j m b bprime first last answer rounded phase", data)
    print("misses for full, rounding, phase",
          [sum(r[i] != r[0] for r in data) for i in (10, 11, 12)])
    extra = list(controls())
    write("controls.csv", "n g4 xi m b bprime answer wrong_gap", extra)
    print("misses", sum(r[-2] != r[0] for r in extra),
          "smallest wrong-stride gap", min(r[-1] for r in extra))
