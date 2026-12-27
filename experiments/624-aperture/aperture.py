"""Bound the single exposure and count records by components."""

import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 10**12


def budget():
    for n, r, h in product((1024, 1536, 2048, 4096, 8192), range(4), (0, 1, 2, 10)):
        length = F(96, n)
        time = F(3, 2)
        radius = F(r, 64)
        error = F(h, 1000)
        lo, hi = time-radius, time+radius
        assert radius+F(1, 8)+F(1, 16) <= F(15, 64)
        assert hi*length <= F(3, 20) and (1+error)/n <= F(1, 1000)
        remainder = F(72, 100)*(1+error)**2*hi**4*length**2
        vector = 18*error+9*error**2
        noise = F(1, 50)
        small = 3*hi*(1+error)**2/4+(1+vector)/16
        large = 3*lo*(1-error)**2*F(15, 64)+(5-vector)/16
        threshold = F(23, 18)
        bits = 1
        while F(1, 2**bits) > noise*(length/n)**2:
            bits += 1
        yield (n, r, h, (SCALE*(threshold-small-remainder-noise))//1,
               (SCALE*(large-threshold-remainder-noise))//1, bits)


def records():
    for n in range(6, 17, 2):
        even = sum(1 << j for j in range(0, n, 2))
        for mask in (0, 1, 3, 5, 7, 15, even):
            erased = (mask & even).bit_count(), (mask & ~even).bit_count()
            # Each intact parity cycle has a single product constraint.
            free = sum(n//2-max(1, e) for e in erased)
            distance = max(0, 2-max(erased))
            yield n, mask, 1 << free, distance


def save(file, columns, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "n r h smaller12 larger12 adc", budget())
    save("controls.csv", "n mask classes distance", records())
