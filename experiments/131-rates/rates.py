"""Slow local relaxation of a stationary twist. Run python run.py 131."""
import csv
from math import acos, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
MODES = ("L h d n m gamma rho2 kappa mu_low mu_high endpoint C optimum low_only "
         "R tau R_opt tau_opt ratio_gamma ratio_tau ratio_tau_opt")
CONTROLS = "m J critical cancel R_cancel undamped critical_value cancel_value next_value"
TRACES = ("m setting gamma epsilon tick linear measured residual winding_plus winding_minus "
          "minimum_plus minimum_minus")


def cases():
    for L,last,gamma in ((216,3,.06),(162,1,.079)):
        for m in range(last+1):
            yield L,1/16,.025,m,gamma
    for L in (2508,5568):
        for h in (.125,.0625):
            for m in (1,3):
                yield L,h,.4*h,m,.06
    for L in (2544,4320):
        for m in (0,3):
            yield L,.0625,.025,m,.06
    for L in (216,432,864):
        yield L,.0625,.025,L//27,.06
    yield 6,1,.81,0,.06


def spectrum(L,h,d,m,gamma):
    n = int(L/h)
    theta = 2*pi*m/n
    rho2 = 1-4*sin(theta/2)**2/h**2
    a = 4*cos(theta)/h**2
    b = 16*sin(theta)**2/h**4
    kappa = cos(theta)-2*sin(theta)**2/(h*h*rho2)
    assert 0<d*gamma<=2 and rho2>0 and kappa>0 and d*d*(4/h**2+2)<4
    def split(l):
        x = sin(pi*l/n)**2
        mid = rho2+a*x
        root = sqrt(rho2**2+b*x*(1-x))
        # Rationalize the smaller eigenvalue.
        return x*(a*(a*x+2*rho2)-b*(1-x))/(mid+root),mid+root
    low = min(2*rho2,split(1)[0])
    high = split(n//2)[1]
    def critical(mu):
        return 2*sqrt(mu*(1-d*d*mu/4))
    edge = "low" if critical(low)<=critical(high) else "high"
    mu = low if edge=="low" else high
    C = abs(1-d*d*mu/2)
    optimum = critical(mu)
    q = optimum*d/2
    def radius(g):
        if g<=q:
            return sqrt((1-g)/(1+g))
        return (C+sqrt((g-q)*(g+q)))/(1+g)
    R,R_opt = radius(gamma*d/2),radius(q)
    tau,tau_opt = -d/log(R),-d/log(R_opt)
    return (L,h,d,n,m,gamma,rho2,kappa,low,high,edge,C,optimum,critical(low),
            R,tau,R_opt,tau_opt,optimum*L/(4*pi),tau*4*pi*pi/(gamma*L**2),tau_opt*2*pi/L)


def linear(C,d,gamma,end):
    g = gamma*d/2
    old,now = 1.,1.
    yield now
    for _ in range(end):
        old,now = now,(2*C*now-(1-g)*old)/(1+g)
        yield now


def control(row):
    C,d,critical = row["C"],row["d"],row["optimum"]
    J = round(pi/acos(C)-.5)
    def value(gamma):
        return list(linear(C,d,gamma,J))[-1]
    free,slow = value(0.),value(critical)
    assert free<0<slow
    a,b = 0.,critical
    for _ in range(60):
        t = (a+b)/2
        if value(t)<0:
            a = t
        else:
            b = t
    gamma = (a+b)/2
    g = d*gamma/2
    at,after = list(linear(C,d,gamma,J+1))[-2:]
    return row["m"],J,critical,gamma,sqrt((1-g)/(1+g)),free,slow,at,after


def paired(row,stop,label,gamma,eps):
    m,n,h,d = (row[k] for k in ("m","n","h","d"))
    theta = 2*pi*m/n
    phi = 2*pi/n
    t = np.arange(n)*phi
    c = 2*sin(theta)*sin(phi)/h**2
    aX = 4*cos(theta)*sin(phi/2)**2/h**2
    coeff = c/(aX+2*row["rho2"]-row["mu_low"])
    carrier = np.exp(1j*m*t)
    mode = (coeff*np.sin(t)+1j*np.cos(t))*carrier
    norm = (abs(mode)**2).sum()
    wave = sqrt(row["rho2"])*carrier
    u = np.stack((wave+eps*mode,wave-eps*mode))
    old = u.copy()
    g = gamma*d/2
    for j,y in enumerate(linear(row["C"],d,gamma,max(stop))):
        if j in stop:
            change = (u[0]-u[1])/(2*eps)
            measured = (change*mode.conj()).real.sum()/norm
            error = sqrt((abs(change-y*mode)**2).sum()/norm)
            turns = np.angle(u.conj()*np.roll(u,-1,axis=1)).sum(axis=1)/(2*pi)
            yield (m,label,gamma,eps,j,y,measured,error,*map(round,turns),*abs(u).min(axis=1))
        if j<max(stop):
            lap = (np.roll(u,1,axis=1)+np.roll(u,-1,axis=1)-2*u)/h**2
            force = (1-abs(u)**2)*u
            old,u = u,(2*u-(1-g)*old+d*d*(lap+force))/(1+g)


def trajectories(params):
    for row,control_row in params:
        m,J,critical,cancel,*_ = control_row
        stop = {0,1,J,J+1,*(round(t*row["tau_opt"]/row["d"]) for t in (1,2,4,8))}
        for label,gamma in (("light",.054),("critical",critical),("reference",.06),("single",cancel)):
            for eps in (.001,.0001):
                yield from paired(row,stop,label,gamma,eps)
            print("131",m,label,flush=True)


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        keys = header.split()
        out.writerow(keys)
        for record in rows:
            assert len(record)==len(keys)
            out.writerow(record)


def main():
    modes = [spectrum(*params) for params in cases()]
    selected = [dict(zip(MODES.split(),row,strict=True)) for row in modes[:2]]
    controls = [control(row) for row in selected]
    save("modes",MODES,modes)
    save("controls",CONTROLS,controls)
    save("trajectories",TRACES,trajectories(zip(selected,controls,strict=True)))


if __name__=="__main__":
    main()
