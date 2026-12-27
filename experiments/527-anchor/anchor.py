"""Read the count and peak index under a one-return selection error."""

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
    assert abs(y) < D(".07")
    return F*(-y/2).exp()+bias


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
    return tuple(cut(b*10**55) for b in values)


def wait(b):
    return cut(30*(PI/(1-b/F)).sqrt())


def read(h, b, late):
    m = wait(b)
    x = 2*(F/b).ln()
    gap = 2*(b/late).ln()
    assert positive(F-h) and gap > D("1e-4")
    n = count(PI*m/gap, x)
    k = n/R
    j = cut(D(n)/2+k*x/PI+D(".5"))
    Z = PI*(j-D(n)/2)-k*x
    bit = int(positive(x-12*(F/h).ln()))
    J = n//2
    if n % 2 or j == J+4:
        plain = j-J-3
    elif j == J+1:
        plain = -1
    elif positive(abs(Z)-D(".004")):
        plain = j-J-2-int(Z > 0)
    else:
        plain = 9
    decoded = j-J-3+bit if n % 2 == 0 and j in (J+2, J+3) else plain
    return bit, n, j, plain, decoded


def tests():
    for n in (10**7, 10**7+1, 102334155, 1134903170):
        noise = D(".9")/(D(n).sqrt()*n)
        for case in range(5):
            first = n//2+1-int(case == 4 and n % 2 == 0)
            for s in (-1, 0, 1):
                j = first+2+s
                for sign in (-1, 1):
                    h = sample(case, n, first, sign*noise)
                    b = sample(case, n, j, -sign*noise)
                    m = wait(b)
                    late = sample(case, n, j+m, sign*noise)
                    yield (n, case, s, sign, first, j, m, *display(h, b, late),
                           *read(h, b, late))


def controls():
    for p in (1, 2, 10, 100):
        n = 10**7*p*p
        k = n/R
        early = F*(1-PI/k**4)
        assert k == int(k) and 20*k**2 > 2*k
        for offset in (2, 3):
            j = n//2+offset
            b = F*(-PI*offset/(2*k)).exp()
            m = wait(b)
            late = F*(-PI*(offset+m)/(2*k)).exp()
            for i, h in enumerate((early, F*(-PI/(2*k)).exp())):
                yield (n, j, n//2+i, offset-i-2, *display(h, b, late),
                       m, *read(h, b, late))


def write(name, cols, rows):
    with (HERE/name).open("w", newline="") as handle:
        out = csv.writer(handle, lineterminator="\n")
        out.writerow(cols.split())
        out.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    rows = list(tests())
    write("tests.csv", "n case s sign first j m h b later bit count index plain decoded", rows)
    print("count, index, decoded misses",
          [sum(r[i] != r[j] for r in rows) for i, j in ((0, 11), (5, 12), (2, 14))],
          "without bit unresolved", sum(r[13] == 9 for r in rows))
    extra = list(controls())
    write("controls.csv", "n j first s h b later m bit count index plain decoded", extra)
    print("without bit unresolved", sum(r[11] == 9 for r in extra),
          "decoded misses", sum(r[3] != r[12] for r in extra))
