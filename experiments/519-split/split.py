"""Three genuine peaks. Decode one counting error in either direction."""

import csv
from decimal import Decimal as D, getcontext
from math import floor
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
OFFSETS = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1))
DECODE = {2*i-j: (i, j) for i, j in OFFSETS}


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
    return tuple(cut(b*10**30) for b in values)


def observations(n, case, j, i, z, signs):
    noise = D(".9")/(D(n).sqrt()*n)
    b0 = sample(case, n, j, noise*signs[0])
    m = cut(20*(PI/(1-b0/F)).sqrt())
    b1 = sample(case, n, j+m//3+i, noise*signs[1])
    b2 = sample(case, n, j+m+i+z, noise*signs[2])
    return m, b0, b1, b2


def tests():
    for n in (10**7, 10**7+1, 102334155, 1134903170):
        for case in range(5):
            j = n//2+2-int(case == 4 and n % 2 == 0)
            for i, z in OFFSETS:
                for index, signs in enumerate(SIGNS):
                    m, b0, b1, b2 = observations(n, case, j, i, z, signs)
                    gap = 2*(b0/b2).ln()
                    assert gap > D(".0001")
                    L = m*2*(b0/b1).ln()/gap - m//3
                    code = cut(3*L+D(".5"))
                    w = m+sum(DECODE[code])
                    answer = count(PI*w/gap, 2*(F/b0).ln())
                    wrong = cut(abs(R*PI*m/gap-n))
                    yield (n, case, i, z, index, j, m, *display(b0, b1, b2),
                           cut(L*10**9), code, answer, wrong)


def controls():
    for p in (1, 2, 3, 10):
        n = 10**7*p**4
        k, m = n/R, 40000*p**2
        first = F*(1-PI/k)
        x = 2*(F/first).ln()
        for sign in (-1, 1):
            for i, z in ((sign, 0), (0, -sign)):
                w = m+i+z
                y = PI*(w+2)/k
                mid = x+(D(".5")+D(sign)/(2*m))*(y-x)
                heights = (first, F*(-mid/2).exp(), F*(-y/2).exp())
                costs = []
                for b, dist in zip(heights, (0, m//2+i, w)):
                    a = F*(-PI*(2+dist)/(2*k)).exp()
                    costs.append(n*D(n).sqrt()*(abs(b-a)+2*a/k**2))
                # L is sign/2 by identity. The direction i+z is known here.
                measured = 4*m*(first/heights[1]).ln()/(y-x) - m
                assert abs(measured-sign) < GUARD
                answer = count(PI*(m+i+z)/(y-x), x)
                yield (n, i, z, m, *display(*heights), sign,
                       -cut(-max(costs)*10**9), answer)


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    data = list(tests())
    write("tests.csv", "n case e1 e2 pattern j m b0 b1 b2 L code answer uncorrected", data)
    print("wrong direction or part", sum(row[-3] != 2*row[2]-row[3] for row in data))
    print("wrong answer", sum(row[0] != row[-2] for row in data))
    print("largest |L-code/3| in billionths, rounded L",
          max(abs(3*row[-4]-row[-3]*10**9) for row in data), "over 3")
    print("minimum nominal gap on slips", min(row[-1] for row in data if row[-3]))
    extra = list(controls())
    write("controls.csv", "n e1 e2 m b0 b1 b2 twiceL cost answer", extra)
    print("control misses", sum(row[0] != row[-1] for row in extra),
          "maximum cost in billionths", max(row[-2] for row in extra))
