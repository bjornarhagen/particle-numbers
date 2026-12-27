"""317. Spatially shifted input copies on a single nonlinear ring."""
import csv
from math import exp, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CASES = [(3,4,7),(3,7,4),(7,3,4),(0,0,-1),
         (0,0,0),(-7,3,-4),(40,56,96),(-1,-1,-1)]


def launch(theta, counts, q=8, shifts=(1,3,4), phase=True, distort=False, offset=0):
    freq = q*np.asarray(counts)+np.asarray(shifts)
    angles = np.outer(freq,theta)
    if phase:
        angles += pi*np.array([[1/2],[1/7],[1/3]])
    if distort:
        x = q*theta
        angles += np.array([np.sin(2*x),np.cos(x),np.sin(3*x)])/512
    return np.exp(1j*angles).mean(axis=0)+offset


def evolve(y, steps):
    # y = exp(t/4) v. Its initial time derivative vanishes.
    velocity = np.zeros_like(y)
    omega = np.fft.fftfreq(len(y), 4/len(y))
    h = 1/(16*steps)
    a = 1/(2-2**(1/3))
    stages = []
    for dt in (a*h,(1-2*a)*h,a*h):
        stages.append((dt,np.cos(dt*omega),dt*np.sinc(dt*omega/pi),
                       -omega*np.sin(dt*omega)))
    for j in range(steps):
        t = j*h
        for dt,c,s,b in stages:
            velocity += dt/2*(17/16-exp(-t/2)*np.abs(y)**2)*y
            Y,V = np.fft.fft(y),np.fft.fft(velocity)
            y = np.fft.ifft(c*Y+s*V)
            velocity = np.fft.ifft(b*Y+c*V)
            t += dt
            velocity += dt/2*(17/16-exp(-t/2)*np.abs(y)**2)*y
        if j+1 in (steps*4//5,steps):
            t = (j+1)*h
            yield round(1/t),exp(-t/4)*y


def tags():
    for N,steps in ((2048,80),(4096,160)):
        theta = np.arange(N)*(2*pi/N)
        for counts in CASES:
            for changed in (0,1):
                W = 1+changed*np.cos(8*theta)/512
                field = launch(theta,counts,distort=changed,offset=changed*8e-7)
                for d,v in evolve(field,steps):
                    mean = np.mean(W*v)
                    yield (*counts,changed,N,d), (mean.real,mean.imag,abs(mean)**2)


def controls():
    theta = np.arange(4096)*(2*pi/4096)
    for case,counts,q,third,offset in (
        ("double",(-1,-1,-1),7,4,0),
        ("match",(40,56,96),7,4,0),
        ("shift",(-2,-4,-6),8,5,0),
        ("pixels",(0,0,-1),8,4,0),
        ("offset",(0,0,-1),8,4,2e-4)):
        field = launch(theta,counts,q,(1,3,third),False,offset=offset)
        result = dict(evolve(field,160))[16]
        if case == "pixels":
            pixels = result.reshape(8,-1)
            means = (("pixels",pixels.mean(axis=1).mean()),
                     ("points",pixels[:,0].mean()))
        else:
            means = ((case,result.mean()),)
        for label,mean in means:
            yield (label,*counts,q,third), (abs(mean),abs(mean)**2)


def save(name,header,rows):
    with (HERE/name).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        for labels,measurements in rows:
            writer.writerow([*labels,*(f"{x:.16f}" for x in measurements)])


if __name__ == "__main__":
    save("tags.csv","a b c distorted sites inverse_time real imag power",tags())
    save("controls.csv","case a b c q third magnitude power",controls())
