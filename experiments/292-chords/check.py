"""292. Evolve the modes in time and integrate apertures by quadrature."""
import argparse
import csv
from math import cos, exp, fsum, isqrt, pi, sin
from pathlib import Path

BASE = Path(__file__).resolve().parent


def read(name, names):
    with (BASE/name).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == names
        rows = list(table)
        assert all(len(row) == len(names) for row in rows)
    return rows


def movie(modes, frames, start=0):
    """Trace the field at the origin, including frame zero."""
    def turn(t):
        return complex(cos(2*pi*t), -sin(2*pi*t))

    trace = [0j]*frames
    for k in modes:
        field = turn(start*k*k)
        advance = turn(k*k/frames)
        for i in range(frames):
            trace[i] += field
            field *= advance
    return [abs(z)**2 / len(modes) for z in trace]


def exposure(n, modes, width):
    panels = 256
    totals = [0.0]*n
    for i in range(panels+1):
        weight = 1 if i in (0, panels) else (4 if i%2 else 2)
        start = width*(2*i/panels-1)/n**2
        for j, v in enumerate(movie(modes, n, start)):
            totals[j] += weight*v
    return max(totals[1:])/(3*panels)


def replay(n):
    modes = range(-(n//2), n-n//2)
    on_time = movie(modes, n)
    assert abs(on_time[0]-n) < 1e-8
    assert max(abs(v-round(v)) for v in on_time) < 1e-8
    peaks = dict(ideal=max(on_time[1:]), first=on_time[1])
    for label, scale in (("early12", -12), ("late12", 12), ("early4", -4),
                         ("early2", -2), ("early1", -1)):
        trace = movie(modes, n, 1/(scale*n*n))
        peaks[label] = max(trace[1:])
    edge = trace[1 if n%4 == 3 else -1]
    # A pure n-turn winding has only mode n, with unit gain.
    peaks["pure"] = max(movie([n], n)[1:])
    peaks["cap5"] = max(movie([k for k in modes if abs(k) <= 2], n)[1:])
    grid = (n//2)**2 + 1
    average = fsum(movie(modes, grid))/grid
    exact = 2 - (2-n%2)/n
    assert abs(average-exact) < 1e-8
    peaks["cycle"] = exact
    if n <= 31:
        peaks["box12"] = exposure(n, modes, 1/12)
        peaks["box1"] = exposure(n, modes, 1)
    return peaks, edge


def check(details):
    names = "ideal early12 late12 early4 early2 early1 first pure cap5 cycle box12 box1".split()
    strip = read("strip.csv", ["n", "composite", *names])
    summary = read("shutters.csv", "setting lo hi primes prime_lit composites composite_dark "
                   "prime_high composite_low edge_error".split())
    assert len(strip) == 100
    data = {n: replay(n) for n in range(2, 102)}
    prime = {n for n in data if all(n%j for j in range(2, isqrt(n)+1))}
    for n, row in enumerate(strip, 2):
        assert row[:2] == [str(n), str(int(n not in prime))]
        peaks, _ = data[n]
        assert set(peaks) == set(names if n <= 31 else names[:-2])
        for label, bit in zip(names, row[2:]):
            if label not in peaks:
                assert bit == ""
                continue
            p = peaks[label]
            assert abs(p-1.5) > 2e-8 or (n, label) == (4, "cycle")
            assert bit == str(int(p > 1.5)), (n, label, bit, p)

    expected = {(name, 2, 31 if name.startswith("box") else 101) for name in names}
    expected.update({("early1", 2, 31), ("early1", 17, 101), ("early1", 67, 101),
                     ("cap5", 31, 101)})
    for name, start, stop, np, fp, nc, fn, high, low, err in summary:
        lo, hi = int(start), int(stop)
        expected.remove((name, lo, hi))
        group = set(range(lo, hi+1))
        bright = {n for n in group if data[n][0][name] > 1.5}
        p, c = group & prime, group - prime
        assert [len(p), len(p & bright), len(c), len(c-bright)] == list(map(int, [np, fp, nc, fn]))
        tolerance = 2e-8 if name.startswith("box") else 1e-8
        assert abs(max(data[n][0][name] for n in p)-float(high)) < tolerance
        assert abs(min(data[n][0][name] for n in c)-float(low)) < tolerance
        if (name, lo) == ("early1", 67):
            assert abs(max(abs(data[n][1]-2) for n in p)-float(err)) < 1e-8
        else:
            assert not err
        if details:
            print(f"{name:8} {lo:2}–{hi:3}  false lights {fp}/{np}, missed composites {fn}/{nc}")
    assert not expected

    assert exp(pi/36)-1 < .092
    assert 1.092**2 < 1.2 and 2*.908**2 > 1.64
    assert 31*(pi/2)**4*(2/256)**4/180 < 5e-9
    tests = {}
    for name in ("ideal", "early12", "late12", "box12"):
        tests[name] = all((p[name] < 1.20 if n in prime else p[name] > 1.64)
                          for n, (p, _) in data.items() if name in p)
    tests["edge"] = all(abs(data[n][1]-2) < .25 for n in prime if n >= 67)
    tests["early"] = all(data[n][0]["early1"] > 1.5 for n in prime if n >= 17)
    def count(name):
        return sum(data[n][0][name] > 1.5 for n in prime if n <= 31)
    tests["box"] = count("box1") < count("early1")
    tests["first"] = all(data[n][0]["first"] <= 1.5 for n in data if n%2 and n not in prime)
    tests["pure"] = all(abs(p["pure"]-1) < 1e-8 for p, _ in data.values())
    tests["cap"] = all(data[n][0]["cap5"] > 1.5 for n in prime if n >= 31)
    tests["cycle"] = all(data[n][0]["cycle"] > 1.5 for n in prime if n != 2)
    print("292 checked 100 lengths and 16 comparisons. Failed predictions",
          [name for name, passed in tests.items() if not passed])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
