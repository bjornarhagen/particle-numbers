"""Test whether a more accurate initial vibration reduces the early outgoing pulse."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, cos, pi, sin, sqrt
import os

import numpy as np

import decay
import emission
import profiles as p
import radial
import spectrum


COLUMNS = "sigma fixed_change derivative dw drift mean_u mean_v second_u second_v second_z"


def cases():
    for key in decay.cases():
        if key[3] in (.9893, .9895, .98955):
            yield key


def prepare(h, width, dt, w):
    (r, u, v, sigma, mode), predicted = decay.predict(h, width, dt, w)
    assert predicted[0] >= 3
    a, U, V = r[1:-1], u[1:-1], v[1:-1]
    matrix, gap = spectrum.operators(a, (U, V), w, dt)
    assert 2*sigma < gap
    x, y, z = 2*mode
    g = p.G
    # Coefficients of cos², sin² and cos sin in the negative cubic terms.
    cx = -3*U*x*x-g*(U*y*y+2*V*x*y)
    cy = -g*(V*x*x+2*U*x*y)-48*V*y*y
    sx, sy = -g*U*z*z, -16*V*z*z
    cross = -(2*g*U*x+32*V*y)*z
    source = .5*np.array([cx-sx, cy-sy, cross])
    second = emission.solve(matrix(2*sigma), h*h*a*source).real/a

    def static(first, second):
        # Replace the unused mean phase block with a nonsingular one.
        blocks = list(matrix(0))
        blocks[3] = np.full_like(a, 3.)
        rhs = h*h*a*np.array([first, second, np.zeros_like(a)])
        return emission.solve(blocks, rhs).real[:2]/a

    mean = static(.5*(cx+sx), .5*(cy+sy))
    tangent = static(np.zeros_like(a), 2*w*V)
    theta, shift = 2*asin(w*dt/2), sigma*dt
    omega = sin(theta)/dt
    factor = sqrt(1-(w*dt/2)**2)

    def integrate(q):
        return 4*pi*h*np.sum(a*a*q)

    change = integrate(omega*(2*V*mean[1]+.5*cos(shift)*(y*y+z*z))
                       +cos(theta)*sin(shift)*y*z/dt)
    derivative = integrate(cos(theta)/factor*V*V+2*omega*V*tangent[1])
    dw = -change/derivative
    mean += dw*tangent
    drift = dw/factor
    summary = sigma, change, derivative, dw, drift, *p.center(mean), *p.center(second)
    return (r, u, v, sigma, 2*mode, mean, second, drift), summary


def layers(info, dt, w, scale, phase):
    r, u, v, sigma, mode, mean, second, drift = info
    theta = 2*asin(w*dt/2)
    h = r[1]

    def sample(i):
        angle = phase+i*dt*sigma
        x, y, z = mode
        a, b, c = second
        real = (scale*cos(angle)*np.array([x, y])
                +scale**2*(mean+cos(2*angle)*np.array([a, b])))
        imag = scale*sin(angle)*z+scale**2*sin(2*angle)*c
        U = r*(u-1+np.pad(real[0], 1))
        V = r*(v+np.pad(real[1]+1j*imag, 1))*np.exp(1j*i*(theta+dt*scale**2*drift))
        return np.array([U, V.real, V.imag])

    cur, old = sample(0), sample(-1)

    def charge():
        return 4*pi*h/dt*(old[1]@cur[2]-old[2]@cur[1])

    q = 4*pi*h*sin(theta)/dt*np.sum((r*v)**2)
    before = charge()
    shift = (q-before)/(4*pi*h*np.sum(cur[1:]**2))
    old[1] += dt*shift*cur[2]
    old[2] -= dt*shift*cur[1]
    return cur, old, (q, before, charge())


def main():
    step = radial.compile_radial()
    radial.controls(step)
    prepared = {}
    with (p.HERE/"corrections.csv").open("w", newline="") as a:
        writer = csv.writer(a, lineterminator="\n")
        writer.writerow((decay.KEY+" "+COLUMNS).split())
        for key in dict.fromkeys(case[:4] for case in cases()):
            prepared[key], corrections = prepare(*key)
            writer.writerow((*key, *corrections))
    with (p.HERE/"trials.csv").open("w", newline="") as b, \
         (p.HERE/"windows.csv").open("w", newline="") as c:
        summary, readings = [csv.writer(file, lineterminator="\n") for file in (b, c)]
        summary.writerow((decay.RUN+" "+decay.START).split())
        readings.writerow((decay.RUN+" "+decay.WINDOW).split())

        def run(key):
            info = prepared[key[:4]]
            _, _, dt, w, scale, j = key
            return decay.monitor(step, key, info[0], *layers(info, dt, w, scale, j*pi/2))

        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for row, samples in pool.map(run, cases()):
                summary.writerow(row)
                readings.writerows(samples)
                b.flush()
                c.flush()


if __name__ == "__main__":
    main()
