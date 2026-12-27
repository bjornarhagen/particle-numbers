"""Exact tensor-product quadrature and polynomial extrapolation."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(name, headers):
    with (ROOT/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == headers.split()
        return [tuple(map(Q, row)) for row in reader]


def quadrature(degree):
    # Integrate each Lagrange basis polynomial on [0,1].
    nodes = [Q(k, degree) for k in range(degree+1)]
    rule = []
    for x in nodes:
        p = [Q(1)]
        for y in nodes:
            if x != y:
                p = [(a-y*b)/(x-y) for a, b in zip([0]+p, p+[0], strict=True)]
        rule.append((x, sum(c/(i+1) for i, c in enumerate(p))))
    for i in range(degree+1):
        assert sum(w*x**i for x, w in rule) == Q(1, i+1)
    return rule


def replay(rule, h, lam):
    width = h*h

    def pulse(z):
        u = min(Q(1), z/width)
        value = 30*u*u*(1-u)**2/h
        mass = h*u**3*(10-15*u+6*u*u)
        return value, mass

    raw = leakage = off = Q(0)
    for (x, wx), (y, wy) in product(rule, repeat=2):
        parts = [(width*x*y, width*y, width**2*y),
                 (width*x, width+(1-width)*y, width*(1-width))]
        for a, b, jac in parts:
            if not jac:
                continue
            left, base = pulse(a)
            right, top = pulse(b)
            r = (left+right)/2+lam*(b-a)*(top-base)
            weight = wx*wy*jac
            raw += weight*(1+a+2*b)*r*r
            leakage += weight*(1+a+2*b)*r*(1+lam*(b-a)**2)
            off += weight*a*r*r
    cost = sum(w*(60*x*(1-x)*(1-2*x))**2 for x, w in rule)/width**2
    return raw, leakage, off, cost


def extrapolate(values):
    # Six is a common upper bound for the degrees in width.
    points = [(Q(1, 4**i), y) for i, y in enumerate(values)]

    def at(z):
        return sum(y*prod((z-u)/(x-u) for u, _ in points[:7] if u != x)
                   for x, y in points[:7])

    assert all(at(x) == y for x, y in points[7:])
    return at(0)


def verify(details):
    tests = read("tests.csv", "n mode J error cross mixed")
    controls = read("controls.csv", "n mode zero scaled slope")
    rule = quadrature(14)
    for test, control, (n, mode) in zip(tests, controls, product(range(9), range(2)),
                                        strict=True):
        h = Q(1, 2**n)
        lam = Q(7*mode, 64)
        raw, cross, off, cost = replay(rule, h, lam)
        assert test == (n, mode, raw, (raw-Q(5, 7))/h**2, cross, cross/h)
        assert control == (n, mode, off, off/h**2, cost)
        assert off > 0 and cost == Q(120, 7)/h**4
    for mode in range(2):
        lam = Q(7*mode, 64)
        error = extrapolate([row[3] for row in tests[mode::2]])
        mixed = extrapolate([row[5] for row in tests[mode::2]])
        scaled = extrapolate([row[3] for row in controls[mode::2]])
        assert error == Q(3, 7)+7*lam/12
        assert mixed == 1+5*lam/12
        assert scaled == Q(5, 28)
        if details:
            print("Mode", mode, "limits", error, mixed, scaled)
    print("599 verified 18 concentration tests and 18 width controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
