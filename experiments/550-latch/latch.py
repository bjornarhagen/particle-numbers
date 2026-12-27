"""550. Drive the real uniform mode with two opposed rectangular pulses."""

import csv
from decimal import Decimal as D, getcontext
from math import floor
from pathlib import Path

getcontext().prec = 115
HERE = Path(__file__).resolve().parent


def arc(n):
    return sum(D((-1)**j)/((2*j+1)*n**(2*j+1)) for j in range(95))


PI = 16*arc(5)-4*arc(239)
F = (-5*PI/8).exp()
LAMBDA = (D(17).sqrt()-1)/4
A = LAMBDA+D(".5")


def positive(x):
    assert abs(x) > D("1e-55")
    return x > 0


def display(x):
    y = 10**6*x
    assert floor(y-D("1e-14")) == floor(y+D("1e-14"))
    return floor(y)


def flow(state, duration, force_area=0):
    """Power series for position and velocity in the local unit time interval."""
    assert 0 < duration < D(".38")
    u, v = state
    x, y, square = [u], [v], []
    for k in range(52):
        square.append(sum(x[j]*x[k-j] for j in range(k+1)))
        cube = sum(square[j]*x[k-j] for j in range(k+1))
        force = force_area if k == 0 else 0
        x.append(duration*y[k]/(k+1))
        y.append((duration*(x[k]-cube-y[k]/2)+force)/(k+1))
    return sum(x), sum(y)


def trial(j, case, rho, zeta, mode=0):
    U = 4110*3**(j-1)-10
    h = D(1)/U**2
    fields = [(U+4)**2, 3*(U+2)**2, 3*(U+4)**2, 3*(U+6)**2, (3*U+16)**2]
    k = fields[case+2]
    n = 5*k//2
    bias = D(".9")*rho/(D(n).sqrt()*n)
    b1 = F*(-PI/(2*k)).exp()+bias
    pilot = (PI/(2*(F/b1).ln())).sqrt()
    label = 0
    while positive(pilot-(4110*3**label-10)):
        label += 1
    assert label == j
    m = 663300*3**label
    L = m*99//100
    bL = F*(-PI*L/(2*k)).exp()-bias
    q = PI*L/(2*(F/bL).ln())
    low = 3*(U+2)**2+D(".04")
    high = 3*(U+6)**2-D(".04")
    need = int(positive(q-high))-int(positive(low-q))
    middle = PI*L*(1/low+1/high)/2
    gain = D(1) if mode == 1 else (A*middle).exp()
    first = -b1*(1-100*zeta*h)/10
    second = bL*gain*(1+100*zeta*h)/10
    between = PI*(L-1)/k-6*zeta*h
    if mode == 2:
        between *= D(".5") if case < 0 else D(2)
    state = flow((D(0), D(0)), h, first)
    state = flow(state, between-h)
    u, v = flow(state, h, second)
    z = v+A*u
    early = display(U*u), display(z/h)
    if mode:
        return j, case, mode, n, need, *early
    end_delay = PI*(m-L)/k-(7-3*zeta)*h
    late_u, late_v = flow((u, v), end_delay)
    late_z = late_v+A*late_u
    return (j, case, rho, zeta, n, m, L, need, *early, display(U*late_u),
            display(late_z/h))


def write(name, columns, data):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    labels = (1, 2, 5, 8)
    cases = [trial(j, c, rho, zeta) for j in labels for c in range(-2, 3)
             for rho in (-1, 0, 1) for zeta in (-1, 0, 1)]
    extra = [trial(j, c, 0, 0, mode) for j in labels for c in (-1, 1) for mode in (1, 2)]
    write("tests.csv", "j case rho zeta n m L need u z late_u late_z", cases)
    write("controls.csv", "j case mode n need u z", extra)
    print("required minimum", min(r[7]*r[9] for r in cases if r[7]))
    print("positive readings at deadline", sum(r[-2] >= 0 for r in cases))
    print("wrong signs", [r[:4] for r in cases if (r[9] > 0) !=
                          (r[1] > 0 or (r[1] == 0 and r[3] >= 0))])
    print("controls correct by mode", [sum(r[2] == i and r[4]*r[-1] > 0 for r in extra)
                                       for i in (1, 2)])
