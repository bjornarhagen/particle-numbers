"""308. Independent checks of feasible intervals, bump moments and timing."""
import argparse
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(file, header):
    with (HERE/file).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        return list(rows)


def exposure(h, error):
    # Expand (h+x)^p before integrating over the centered interval.
    def mu(p):
        return h**p * sum(F(comb(p,j), (j+1)*2**j) for j in range(0,p+1,2))
    even = error + F(100000,24)*mu(4)
    odd = 2*error + F(2000000,120)*mu(5)
    return even/mu(2),odd/mu(3)


def width(tail, a, b):
    s = next(j for j in range(5) if j*j+tail == 16)
    def span(d):
        left = -a-min(16,(d+b)**2+tail)
        right = a-max(0,d-b)**2
        return right-left
    return max(span(d) for d in (0,b,4+b,s-b) if 0 <= d <= 4+b)


def budgets(details, tests):
    fixed = {(t,a,b) for t in (0,7,12,15,16)
             for a in (0,F(1,4),1) for b in (0,F(1,4),F(1,2),F(3,4))}
    timed = {(F(1,d),F(1,e)) for d in (128,256,512,1024,2048)
             for e in (10**8,10**9,10**10)}
    forecasts = {10**8: (), 10**9: (256,512), 10**10: (256,512,1024)}
    count = 0
    for h,err,t,a,b,L,yes in load("budgets.csv","h delta T2 a b L separates"):
        t,a,b,L = map(F,(t,a,b,L))
        assert L == width(t,a,b) and int(yes) == int(L < 7)
        if h:
            h,err = F(h),F(err)
            timed.remove((h,err))
            assert t == 0 and (a,b) == exposure(h,err)
            tests[h,err] = (L < 7) == (h.denominator in forecasts[err.denominator])
        else:
            assert not err
            fixed.remove((t,a,b))
            count += int(yes)
            if t == 7:
                tests[t,a,b] = L >= 7
            if (t,a,b) == (0,0,F(1,2)):
                midpoint = F(7,2)
                assert L == 7 and all(abs(p-midpoint) == b and n*n+p*p == 25
                                      for n,p in ((3,4),(4,3)))
        if details:
            print(h,err,t,a,b,"width",float(L),"separates",yes)
    assert not fixed and not timed
    tests["six"] = count == 6


def controls(details):
    areas = [F(2)]
    for j in range(1,17):
        areas.append(areas[-1]*(2*j)/(2*j+1))
    # E[c h]=1 and E[(c h)^2]=8 force these support and height constants.
    height = 8*areas[8]/areas[16]
    support = 2/(height*areas[8])
    assert 0 < support < F(1,2)
    rows = load("controls.csv","J coverage duration phase_turns_bound mean mean_square tail2")
    todo = {2,4,8,16,32,64}
    for row in rows:
        j,coverage,time,phase,mean,square,tail = map(F,row)
        todo.remove(j)
        assert 2*coverage+support == 1 and time == phase == 1/j
        assert 4*coverage/j > time
        assert mean == 3 and square == 16 and tail == 7
        if details:
            print(j,coverage,time,phase,mean,square,tail)
    assert not todo

    def second(n,p):
        # At z=0 the z² coefficient of h is −8 and the local potential is −2.
        return 2*(F(9,16)-2*8-2-n*n-p*p)
    for n,p in ((3,4),(5,12),(19,49)):
        assert second(n,p) == second(p,n) == F(-279,8)-2*(n*n+p*p)
    assert second(4,0)-second(3,0) == -14


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    details = parser.parse_args().details
    tests = {}
    budgets(details,tests)
    controls(details)
    print("308 verified 75 budgets, six camera layouts and flat controls. Failed predictions",
          [key for key,ok in tests.items() if not ok])
