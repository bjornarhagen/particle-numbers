"""Test a first-order correction computed from the equations, with no training on later labels."""

import csv
import importlib.util
from math import atan2, remainder, sin, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"calibration622.py"
if not PATH.exists():
    PATH = ROOT.parent/"622-calibration"/"calibration.py"
SPEC = importlib.util.spec_from_file_location("calibration622", PATH)
CAL = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CAL)
W = CAL.RATIO


def correction(u):
    return -sin(2*u)-(9*sin(u)+sin(3*u))/8


def unwrap(u, a):
    x = u
    for _ in range(12):
        x = u-a*correction(x)
    assert abs(x+a*correction(x)-u) < 1e-14
    return x


def read_count(sample, angles, label):
    if label:
        c = remainder(sample[label]-tau*label*W, tau)/label
    else:
        _, c = CAL.fit(sample[:8], W)
    read = CAL.reader(W, 0., c)
    return CAL.misses(read, angles, 8)


def scores(angles, a):
    corrected = [unwrap(x, a) for x in angles]
    backward = [unwrap(x, -a) for x in angles]
    bias = [angles[0]]+[x+.0001 for x in angles[1:8]]
    for i in (1, 2, 4, 7, 0):
        yield (i, read_count(angles, angles, i), read_count(bias, angles, i),
               read_count(corrected, angles, i), read_count(corrected, corrected, i),
               read_count(backward, backward, i))


def explore():
    path = ROOT/"tests600.csv"
    if not path.exists():
        path = ROOT.parent/"600-beats"/"tests.csv"
    old = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["a6"]) == 100:
                seq = old.setdefault(int(row["dk7"]), [])
                assert len(seq) == int(row["n"])
                seq.append(atan2(-int(row["velocity"])/W, int(row["Y"])))
    for dk, angles in sorted(old.items()):
        assert len(angles) == 512
        print("600 stored dk7", dk, "peak 7", list(scores(angles, .0001))[3], flush=True)


def trajectory(a, dk):
    _, markers, _, drift, _ = CAL.peaks(a, .25+dk/1e7, W)
    print("Launch", a, dk, "relative drift", drift, flush=True)
    return CAL.phases(markers)


def run():
    tests, controls = [], []
    for a6 in (25, 100, 300, 1000, 3000):
        a = a6/1e6
        for dk in (-10, -2, 0, 2, 4, 10):
            angles = trajectory(a, dk)
            tests.extend((a6, dk, *row) for row in scores(angles, a))
            if dk == 0 and a6 in (300, 1000):
                neg = trajectory(-a, 0)
                for n in range(1, 33):
                    u = tau*n*W
                    x, y = remainder(angles[n]-u, tau), remainder(neg[n]-u, tau)
                    values = correction(u), (x-y)/(2*a), (x+y)/(2*a*a)
                    controls.append((a6, n, *(round(z*1e8) for z in values)))
    return tests, controls


def save(file, header, rows):
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    explore()
    main, paired = run()
    save("tests.csv", "a6 dk7 l raw bias train both reverse", main)
    save("controls.csv", "a6 n predicted measured even", paired)
