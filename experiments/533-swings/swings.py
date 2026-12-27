"""Follow raw noisy swings with rotating-frame Runge-Kutta."""

import csv
from math import ceil, cos, exp, floor, log, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
R = 2.5
T = pi*R/2
F = exp(-T/2)
COLUMNS = "n sign s returns first j m bit h b c count index decoded"


def trajectory(n, steps):
    q = 1/sqrt((n/R)**2-17/16)
    h = pi/steps
    total = floor(4.7/(pi*q)-.5)
    # The derivative direction (sin u, -cos u) is perpendicular
    # to the evaluation vector. In RK4 stage three the stage-two
    # correction therefore drops out of the scalar being cubed.
    grid = [(sin(j*h/2), cos(j*h/2), h*q*q*exp(-q*j*h/4))
            for j in range(2*steps+1)]
    cells = [(*grid[j], *grid[j+1], *grid[j+2]) for j in range(0, 2*steps, 2)]
    kick = sin(h/2)
    a, b = 1., -q
    peaks, dark = [1.], []
    for j in range(total+1):
        w = exp(-q*j*pi/2)
        sign = 1-2*(j % 2)
        if j:
            # Quadratic vertex from the ODE, using derivatives in u.
            slope = b-q*a/4
            bend = -a*(1+q*q*w*a*a)+q*q*a/16-q*b/2
            assert bend < -.99 and abs(slope/bend) < 4*q
            peaks.append(sign*sqrt(w)*(a-.5*slope*slope/bend))
        for i, (s, c, x, S, C, y, se, ce, z) in enumerate(cells):
            k1 = w*x*(a*c+b*s)**3
            mid = a*C+b*S
            k2 = w*y*(mid-.5*kick*k1)**3
            k3 = w*y*mid**3
            k4 = w*z*(a*ce+b*se-kick*k3)**3
            a += (k1*s+2*(k2+k3)*S+k4*se)/6
            b -= (k1*c+2*(k2+k3)*C+k4*ce)/6
            if i+1 == steps//2:
                dark.append(sign*exp(-q*(j+.5)*pi/4)*b)
                if j == total:
                    break
    assert len(peaks) == len(dark) == total+1
    return peaks, dark


def detector(peaks, dark, bias):
    armed = False
    best = None
    returns = []
    previous = 2.
    for peak, low in zip(peaks, dark):
        assert abs(peak) > .15
        for bright, amplitude in ((True, peak), (False, low)):
            light = amplitude**2+bias*min(1., max(-1., amplitude/.15))
            if bright:
                assert .04 < light < previous
                previous = light
            else:
                assert light < .04
            if not armed:
                armed = light <= .04
            elif best is None:
                if light >= .10:
                    best = light
            elif light <= .04:
                returns.append(best)
                best = None
            else:
                best = max(best, light)
    assert returns and previous < .10 and best is None
    return returns


def wait(b):
    return floor(30*sqrt(pi/(1-b/F)))


def read(b, c, bit):
    x = -2*log(b/F)
    r = wait(b)*pi/(-2*log(c/F)-x)
    valid = []
    for N in range(max(1, ceil(R*(r-.382))), floor(R*(r+.382))+1):
        u = max(0., abs(r-N/R)-.132)
        phase = r*x/pi+N/2
        if pi*abs(phase-round(phase)) < T/4-2*(.25+u)**2+.002:
            valid.append(N)
    if len(valid) != 1:
        return 0, 0, 9
    n = valid[0]
    j = round(n/2+n*x/(pi*R))
    J = n//2
    choices = [first for first in ((J+1,) if n % 2 else (J, J+1))
               if 1 <= j-first <= 3]
    if len(choices) == 2:
        choices = [J+1-bit]
    s = j-choices[0]-2 if len(choices) == 1 else 9
    return n, j, s


def trial(n, sign, s, returns):
    start = next(i for i, value in enumerate(returns) if value < F)
    h = returns[start]
    j = start+2+s
    b = returns[j]
    m = wait(b)
    bit = int((h/F)**6 > b/F)
    c = returns[j+m] if j+m < len(returns) else 0.
    result = read(b, c, bit) if c else (0, 0, 9)
    return (n, sign, s, len(returns), start+1, j+1, m, bit,
            round(h*1e7), round(b*1e7), round(c*1e7), *result)


def run(n):
    coarse = trajectory(n, 8)
    fine = trajectory(n, 16)
    delta = max(abs(a*a-b*b) for a, b in zip(coarse[0], fine[0]))
    noise = n**(-1.5)
    print(n, "maximum brightness change / sensor budget", delta/noise)
    assert delta < .01*noise
    for sign in (-1, 1):
        low = detector(*coarse, sign*noise)
        high = detector(*fine, sign*noise)
        for s in (-1, 0, 1):
            row = trial(n, sign, s, high)
            assert row == trial(n, sign, s, low)
            yield row


def write(name, pair):
    rows = [row for n in pair for row in run(n)]
    with (ROOT/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(COLUMNS.split())
        out.writerows(rows)
    complete = [row for row in rows if row[10]]
    correct = sum(row[-3:] == (row[0], row[5], row[2]) for row in complete)
    print(name, len(rows), "trials,", len(complete), "complete,", correct, "correct")


if __name__ == "__main__":
    write("tests.csv", (121393, 121394))
    write("controls.csv", (10000, 10001))
