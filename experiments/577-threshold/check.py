"""Replay a corridor and evaluate sensor offsets via integrated moments."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay570.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"570-corridor"/"check.py"
SPEC = spec_from_file_location("replay570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)


def keys():
    for r in (1, -1):
        for n, a in product((24, 40, 64), (-6, 0, 6)):
            for first, second in ((67, 74), (74, 67)):
                yield 0, n, a, first, second, r
            if n != 40 and a:
                for first, second in ((61, 63), (77, 79)):
                    yield 1, n, a, first, second, r


def integrate(samples, stop, step):
    data = samples[:stop+1:step]
    return step*(sum(data[1:-1])+(data[0]+data[-1])/2)/64


def simulate(cells, rate, details):
    m = line.Replay(cells, rate)
    trials, controls = {}, {}
    for key in keys():
        group, n, a, amp, ref, r = key
        y, p = m.prepare((0, n, a, amp, ref, 1, r))
        initial = m.energy(y, p)
        first, second, point = [], [], []
        for tick in range(297):
            if tick:
                m.advance(y, p, None, 1)
            if tick % 8 == 0:
                m.monitor(y, p, initial)
            power = (1-line.fd.size2(y[2, ::m.sample][line.Y]))/m.b**2
            first.append(np.sum(power))
            second.append(np.dot(power, power))
            point.append(power[64])
        for j in (-2, -1, 0, 1, 2):
            k = key+(j,)
            stop = 288+4*j
            area = 129*stop/64
            mean = integrate(first, stop, 2)
            total = integrate(second, stop, 2)
            fine = integrate(second, stop, 1)
            pixel = point[264+j]
            for gain, bias in product((95, 100, 105), (-1, 0, 1)):
                g, e = gain*.01, bias/(100000*m.b**2)
                value = g*g*total+2*g*e*mean+e*e*area
                center = g*pixel+e
                decisions = (2*int(value >= 5)-1, 2*int(center <= .6)-1)
                controls[k+(gain, bias)] = (value, center, *decisions)
                if gain == 100 and bias == 0:
                    trials[k] = (total, pixel, fine, *decisions)
    if details:
        print(cells, "energy", m.drift, "edge", m.boundary, flush=True)
    assert m.drift < 1e-5 and m.boundary < 1e-7
    assert len(trials) == 260 and len(controls) == 2340
    return trials, controls


def compare(name, extra, n, low, high, details):
    header = "group den a signal reference rho j "+extra
    change = cross = 0.
    with (HERE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        for key, row in zip(sorted(high), reader, strict=True):
            assert tuple(map(int, row[:n])) == key
            assert tuple(map(int, row[-2:])) == high[key][-2:] == low[key][-2:]
            for x, y, code in zip(low[key][:-2], high[key][:-2], row[n:-2], strict=True):
                change = max(change, abs(x-y)/max(1, abs(y)))
                cross = max(cross, abs(y-int(code)*1e-8)/max(1, abs(y)))
    if details:
        print(name, "refinement", change, "cross", cross)
    assert max(change, cross) < 1e-5


def verify(details):
    low, first = simulate(16, 128, details)
    high, second = simulate(24, 256, details)
    compare("tests.csv", "total center finer answer1 answer2", 7, low, high, details)
    compare("controls.csv", "gain bias total center answer1 answer2", 9, first, second, details)
    if details:
        for group in (0, 1):
            for data in (high, second):
                for center in (True, False):
                    rows = [(k[5], v) for k, v in data.items() if k[0] == group and (k[6] == 0) == center]
                    print("grid", group, "central", center, "correct",
                          [sum(v[i] == r for r, v in rows) for i in (-2, -1)], "of", len(rows))
        print("nearest", min(abs(v[0]-5) for v in second.values()),
              min(abs(v[1]-.6) for v in second.values()))
    print("577 verified 260 threshold tests and 2340 readout controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
