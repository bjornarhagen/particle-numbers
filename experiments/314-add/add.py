"""314. Phase shifts at release and coherent measurement of a nonlinear ring."""
import cmath
import csv
from itertools import product
from math import exp, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CASES = [(3,4,7),(3,7,4),(7,3,4),(3,4,-9),
         (0,0,0),(2,2,4),(-7,3,-4),(-1,1,0),
         (63,64,127),(63,64,126),(127,128,255),(127,128,-1)]
SHIFTS = np.array(list(product((1,-1),(1,-1),(1,1j))))
WEIGHTS = SHIFTS.prod(axis=1)/8
ROOTS = np.exp(2j*pi*np.arange(6)/6)


def leading(counts, angles, t):
    a,b,c = counts
    if a+b != c:
        return 0j
    def triangle(n):
        z = -.5+.5j*n
        return ((cmath.exp(z*t)-1-z*t)/(z*z)).real
    alpha,beta,gamma = angles
    direction = cmath.exp(1j*(alpha+beta-gamma))
    return -direction*exp(-t/4)*sum(map(triangle,(0,a,b,c)))/54


def evolve(counts, angles, sites, steps, more):
    shifts = SHIFTS
    if more:
        six = np.column_stack([ROOTS,ROOTS**3,np.ones(6)])
        lost = SHIFTS.copy()
        lost[:,0] = 1
        shifts = np.vstack([shifts,six,lost])
    theta = 2*pi*np.arange(sites)/sites
    waves = np.exp(1j*(np.outer(counts,theta)+np.asarray(angles)[:,None]))/3
    y = np.einsum("ij,jk->ik",shifts,waves)
    velocity = np.zeros_like(y)
    omega = np.fft.fftfreq(sites,4/sites)
    h = 1/(16*steps)
    a = 1/(2-2**(1/3))
    stages = []
    for dt in (a*h,(1-2*a)*h,a*h):
        stages.append((dt,np.cos(omega*dt),dt*np.sinc(omega*dt/pi),
                       -omega*np.sin(omega*dt)))
    for j in range(steps):
        t = j*h
        for dt,c,s,v in stages:
            velocity += (dt/2)*(17/16-exp(-t/2)*abs(y)**2)*y
            Y,V = np.fft.fft(y),np.fft.fft(velocity)
            y = np.fft.ifft(c*Y+s*V)
            velocity = np.fft.ifft(v*Y+c*V)
            t += dt
            velocity += (dt/2)*(17/16-exp(-t/2)*abs(y)**2)*y
        if j+1 in (4*steps//5,steps):
            t = (j+1)*h
            yield round(1/t), exp(-t/4)*y


def controls(field):
    means = field.mean(axis=1)
    full = WEIGHTS @ means[:8]
    four = 2*WEIGHTS[::2] @ means[:8:2]
    six = ROOTS**(-4) @ means[8:14]/6
    alias = WEIGHTS @ field[:8,::field.shape[1]//16].mean(axis=1)
    lost = WEIGHTS @ means[14:]
    return tuple(map(abs,(full,four,six,alias,lost)))


def save(file, header, rows):
    with (HERE/file).open("w",newline="") as stream:
        table = csv.writer(stream,lineterminator="\n")
        table.writerow(header.split())
        for labels,values in rows:
            table.writerow([*labels,*(f"{value:.14f}" for value in values)])


def run():
    readings,tests = [],[]
    for sites,steps in ((1024,40),(2048,80)):
        for counts in CASES:
            for phase,angles in enumerate(((0,0,0),(pi/2,pi/7,pi/3))):
                more = sites == 2048 and counts in CASES[:4] and phase == 0
                for d,field in evolve(counts,angles,sites,steps,more):
                    signal = WEIGHTS @ field[:8].mean(axis=1)
                    theory = leading(counts,angles,1/d)
                    values = (signal.real,signal.imag,theory.real,theory.imag,
                              abs(signal-theory))
                    readings.append(((*counts,phase,sites,d),values))
                    if d == 16 and more:
                        tests.append((counts,controls(field)))
    save("releases.csv","a b c phase sites inverse_time real imag lead_real lead_imag error",
         readings)
    save("controls.csv","a b c full four six sites16 lost_sign",tests)


if __name__ == "__main__":
    run()
