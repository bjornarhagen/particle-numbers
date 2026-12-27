"""304. Independent midpoint fields and sum of individual mode powers."""
import argparse
import csv
from math import cos, fsum, pi, sin, sqrt, tanh, tau
from operator import add, mul
from pathlib import Path

HERE = Path(__file__).resolve().parent
TOL = 1e-8


def load(file, labels):
    with (HERE/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ("M n N "+labels+" max_rad rms_rad X Y X_square Y_square").split()
        return list(reader)


def independent(M, n, N, threshold=False):
    t = [tau*(j+.5)/N for j in range(N)]
    frequencies = [n-k*k for k in range(1, M+1)]

    def mode(d):
        return [complex(cos(x*d), sin(x*d)) for x in t]

    # Form the reference at x=0 before doing the coherent time integral.
    Z = [0j]*N
    for d in frequencies:
        Z = list(map(add, Z, mode(d)))
    if threshold:
        phases = {(K, h): [(pi/4+h)*tanh(K*sin(M*M*x)) for x in t]
                  for h in (-.01, 0, .01) for K in (16, 2)}
    else:
        phases = {"sine": [sin(x)/6 for x in t], "zero": [0]*N}
        for a in (2, .5, 1):
            scale = (3-2*n)*a*sqrt(M)
            phases[str(a)] = [scale*z.imag/(M*sqrt(M)+z.imag**2) for z in Z]

    waves = {case: [complex(cos(g), sin(g)) for g in phase]
             for case, phase in phases.items()}
    powers = dict.fromkeys(waves, 0.)
    for d in frequencies:
        samples = mode(d)
        for case, wave in waves.items():
            powers[case] += abs(sum(map(mul, wave, samples))/N)**2
    for case, phase in phases.items():
        wave = waves[case]
        X = abs(sum(map(mul, Z, wave))/N)
        Y = powers[case]
        peak = max(abs(g) for g in phase)
        assert abs(fsum(phase)/N) < TOL
        rms = sqrt(fsum(g*g for g in phase)/N)
        if threshold:
            assert abs(Y-abs(sum(wave)/N)**2) < TOL and abs(X*X-Y) < TOL
        yield case, (peak, rms, X, Y)


def verify(rows, case, values, details):
    numbers, labels = rows.pop(case)
    assert len(numbers) == 4 and len(labels) == 2
    assert all(abs(float(a)-b) < TOL for a,b in zip(numbers, values)), case
    for flag, value, cutoff in zip(labels, values[2:], (2/pi, .5)):
        predicted = "?" if abs(value-cutoff) <= TOL else str(int(value > cutoff))
        assert flag == predicted, (case, flag, predicted)
    if details:
        print(case, *numbers, *labels)
    return labels


def check(details):
    tests = {}
    unclear = []
    rows = {}
    for M,n,N,case,*data in load("contrasts.csv", "phase"):
        key = int(M),int(n),int(N),case
        assert key not in rows
        rows[key] = data[:4],data[4:]
    assert len(rows) == 100
    for M in (4,8,16,32,64):
        for n in (1,2):
            coarse = {}
            for factor in (4,8):
                N = factor*M*M
                for phase, values in independent(M,n,N):
                    key = (M,n,N,phase)
                    peak,rms,X,Y = values
                    x,y = verify(rows,key,values,details)
                    square = int(n == 1)
                    if "?" in (x,y):
                        unclear.append(key)
                    if y != "?":
                        tests["Y",key] = int(y) == square
                    if x != "?":
                        if phase in ("sine","zero","0.5"):
                            tests["X",key] = int(x) == square
                        elif phase == "2" and M >= 32:
                            tests["X",key] = int(x) != square
                        elif phase == "1" and M == 64:
                            tests["X",key] = int(x) == 0
                    if phase not in ("sine","zero"):
                        a = float(phase)
                        tests["size",key] = (peak <= a/(2*M**.25)+TOL
                                             and rms <= a/sqrt(2*M)+TOL)
                    if rms <= pi/4:
                        tests["power",key] = abs(square-Y) <= sin(rms)**2+TOL
                    if factor == 4:
                        coarse[phase] = X,Y
                    elif M >= 16:
                        a,b = coarse[phase]
                        tests["doubling",key] = max(abs(a-X),abs(b-Y)) < .01
    assert not rows
    for M,n,N,K,offset,*data in load("thresholds.csv", "K offset_rad"):
        key = int(M),int(n),int(N),int(K),float(offset)
        assert key not in rows
        rows[key] = data[:4],data[4:]
    assert len(rows) == 6
    for (K,h), values in independent(4,1,256,threshold=True):
        key = 4,1,256,K,h
        x,y = verify(rows,key,values,details)
        if "?" in (x,y):
            unclear.append(key)
        if y != "?":
            tests["cutoff",key] = int(y) == int(K != 16 or h < .01)
        if values[1] <= pi/4:
            tests["power",key] = 1-values[3] <= sin(values[1])**2+TOL
    assert not rows
    print("304 verified 100 contrasts and six threshold controls. Unresolved", unclear)
    print("Failed predictions", [case for case,ok in tests.items() if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
