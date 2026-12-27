"""Test the second-order launch on the full set of distant wave measurements."""
import csv
from math import pi

import numpy as np

import emission
import prepare
import profiles as p
import radial
import wavelength


def main():
    step = radial.compile_radial()
    radial.controls(step)
    prepared = {}
    with (p.HERE/"corrections.csv").open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow((emission.KEY+" "+prepare.COLUMNS).split())
        for key in dict.fromkeys(case[:4] for case in wavelength.cases()):
            info, summary = prepare.prepare(*key)
            writer.writerow((*key, *summary))
            r, u, v, sigma, *_ = info
            dt, w = key[2:]
            f = np.array([u, v])[:, 1:-1]
            n, _, rate, k, _, coef = emission.harmonics(r[1:-1], f, w, dt)
            assert rate == sigma and n in (5, 7, 8)
            prepared[key] = info, n, k, coef

    def run(key):
        _, _, dt, w, scale, j = key
        info, n, k, coef = prepared[key[:4]]
        layers = prepare.layers(info, dt, w, scale, j*pi/2)
        return wavelength.monitor(step, key, info[0], n, info[3], k, coef, *layers)

    wavelength.record(run)


if __name__ == "__main__":
    main()
