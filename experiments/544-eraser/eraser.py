"""Three-qubit state-vector experiment. Enumerate both measurement orders."""

import csv
from cmath import exp
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
P, D, E = 4, 2, 1                 # bits of |path, detector, environment>
Q = sqrt(.5)
X = ((Q, Q), (Q, -Q))
Z = ((1., 0.), (0., 1.))
HEADER = ("case k j port purity joint d e "
          "x00 x01 x10 x11 z00 z01 z10 z11 w00 w01 w10 w11").split()


def dot(a, b):
    return sum(x.conjugate()*y for x, y in zip(a, b))


def weight(v):
    return dot(v, v).real


def gate(v, bit, matrix, path=None):
    out = list(v)
    for i in range(8):
        if i & bit or (path is not None and i & P != path):
            continue
        j = i | bit
        out[i], out[j] = (a*v[i]+b*v[j] for a, b in matrix)
    assert abs(weight(v)-weight(out)) < 1e-12
    return out


def interact(v, theta, case):
    if case == 4:
        return gate(v, P, ((1., 0.), (0., exp(1j*theta))))
    for sign in ((1, -1) if case == 1 else (1,)):
        for path, angle in ((0, sign*theta/2), (P, -sign*theta/2)):
            c, s = cos(angle), sin(angle)
            v = gate(v, D, ((c, -s), (s, c)), path)
    if case == 2:
        v = [v[(i & P) | ((i & D) >> 1) | ((i & E) << 1)] for i in range(8)]
    return v


def launch(case, theta, path=None):
    # Each vector of a mixture includes the square root of its weight.
    inputs = [0, D] if case == 3 else [0]
    ensemble = []
    for i in inputs:
        v = [0j]*8
        v[i | (path or 0)] = 1/sqrt(len(inputs))
        ensemble.append(interact(gate(v, P, X) if path is None else v, theta, case))
    assert abs(sum(map(weight, ensemble))-1) < 1e-12
    return ensemble


def reduced(ensemble, bit):
    # Trace over the other two bits.
    def entry(a, b):
        return sum(v[i | a]*v[i | b].conjugate() for v in ensemble
                   for i in range(8) if not (i & bit))

    return [[entry(a, b) for b in (0, bit)] for a in (0, bit)]


def project(v, bit, row):
    # Keep unnormalized branches, including the zero vector.
    return gate_project(v, bit, [[a*b.conjugate() for b in row] for a in row])


def gate_project(v, bit, matrix):
    return [matrix[int(bool(i & bit))][0]*v[i & ~bit]
            + matrix[int(bool(i & bit))][1]*v[i | bit] for i in range(8)]


def calibrate(states, bit):
    a, b = (reduced(s, bit) for s in states)
    x, y = (a[i][i].real-b[i][i].real for i in range(2))
    width = hypot(x-y, 2*abs(a[0][1]-b[0][1]))
    # Half of the trace norm of the difference of the two densities.
    optimum = (abs(x+y+width)+abs(x+y-width))/4
    for basis in (X, Z):
        distributions = [[sum(weight(project(v, bit, row)) for v in s)
                          for row in basis] for s in states]
        for dist in distributions:
            assert abs(sum(dist)-1) < 1e-12
        best_success = sum(max(pair) for pair in zip(*distributions))/2
        assert abs(2*best_success-1-(optimum if basis == X else 0)) < 1e-12
    return optimum


def recombine(v, phase):
    return gate(gate(v, P, ((1., 0.), (0., phase))), P, X)


def scan(ensemble, phi):
    phase = exp(1j*phi)
    after = [recombine(v, phase) for v in ensemble]
    marginal = [sum(abs(v[i])**2 for v in after for i in range(8)
                    if i & P == port) for port in (0, P)]
    assert abs(sum(marginal)-1) < 1e-12
    data = [marginal[0]]
    for bit, basis in ((D, X), (D, Z), (E, Z)):
        for port, mass in zip(Z, marginal):
            before = len(data)
            for read in basis:
                detector_first = [project(recombine(project(v, bit, read), phase), P, port)
                                  for v in ensemble]
                port_first = [project(project(v, P, port), bit, read) for v in after]
                for a, b in zip(detector_first, port_first):
                    assert max(abs(x-y) for x, y in zip(a, b)) < 1e-12
                data.append(sum(map(weight, port_first)))
            assert abs(sum(data[before:])-mass) < 1e-12
    return data


def rows(case, k):
    theta = k*pi/16
    ensemble = launch(case, theta)
    refs = [launch(case, theta, path) for path in (0, P)]
    d, e = (calibrate(refs, bit) for bit in (D, E))
    path = reduced(ensemble, P)
    assert all(abs(path[i][i]-.5) < 1e-12 for i in range(2))
    purity = sum(map(weight, path))
    joint = sum(abs(dot(a, b))**2 for a in ensemble for b in ensemble)
    assert abs(joint-(.5 if case == 3 else 1)) < 1e-12
    for j in range(16):
        port, *probs = scan(ensemble, j*pi/8)
        yield (case, k, j, *(round(1e12*x) for x in (port, purity, joint, d, e, *probs)))


if __name__ == "__main__":
    for name, cases in (("tests.csv", (0,)), ("controls.csv", range(1, 5))):
        table = [r for case in cases for k in range(9) for r in rows(case, k)]
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(HEADER)
            out.writerows(table)
        print(name, len(table), "rows")
