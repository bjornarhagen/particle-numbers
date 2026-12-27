"""314. Exact inequalities and independent RK4 on the original damped ring."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COUNTS = ((3,4,7),(3,7,4),(7,3,4),(3,4,-9),
          (0,0,0),(2,2,4),(-7,3,-4),(-1,1,0),
          (63,64,127),(63,64,126),(127,128,255),(127,128,-1))
EPS = 1e-7
CUTOFF = 11e-6


def inequalities():
    lam = R = F(17,16)
    T = F(1,16)
    B,L = lam*R+R**3,lam+3*R**2
    assert 1+F(1,64)+B*T*T/2 < R and L*T*T/2 < 1
    assert 1/(1-L*T*T/2) < F(101,100)
    assert R/4+B*T < F(42,100)
    assert F(101,100)+4*F(42,100)+1 < 4
    assert (1-3*T/4)/(20**2*108) > F(22,10**6)
    assert B*L*T**4/24 < F(67,10**7)
    assert F(67,10)+4 < 11 < 22-F(67,10)-4

    # Index each factor by its two relative phases. Generate all 27 monomials.
    factors = ((0,0),(1,0),(0,1))
    missing = set()
    for a,b,c in product(factors,repeat=3):
        x,y = (u+v-w for u,v,w in zip(a,b,c))
        z = 1-x-y
        coefficient = sum(s**(x+1)*r**(y+1)*(1j)**(q*(z+1))
                          for s,r,q in product((-1,1),(-1,1),(0,1)))
        target = (x,y) == (1,1)
        assert coefficient == (8 if target else 0)
        if not target:
            missing.update([(x-1,y-1),(1-x,1-y)])
    assert missing == {(i,j) for i,j in product(range(-2,3),repeat=2)
                       if (i,j) != (0,0) and min(abs(i),abs(j)) < 2}
    corners = {(0,2),(2,2)}
    seven = set(product(range(3),repeat=2))-corners
    for u,v in seven | corners:
        exceptions = {(i,j) for i,j in seven if (u-i,v-j) not in missing}
        assert exceptions == ({(2-u,0)} if (u,v) in corners else {(u,v)})
    return B*L/24


def average(counts, phase, d):
    a,b,c = counts
    if a+b != c:
        return 0j
    t = 1/d
    s = (np.arange(32768)+.5)*t/32768
    weight = (t-s)*np.exp(-s/2-t/4)
    product_cos = np.cos(a*s/4)*np.cos(b*s/4)*np.cos(c*s/4)
    direction = np.exp(1j*np.pi*phase*(.5+1/7-1/3))
    return -(2/27)*direction*t*np.mean(weight*product_cos)


def filtered(field):
    positive,negative,other,neither = field[:4]
    m1 = positive-negative-other+neither
    positive,negative,other,neither = field[4:8]
    mi = positive-negative-other+neither
    return np.mean(m1+1j*mi)/8


def controls(field):
    w = np.exp(-4j*np.pi/3)
    six = sum(w**j*field[8+j].mean() for j in range(6))/6
    four = (field[0]-field[1]-field[2]+field[3]).mean()/4
    return tuple(map(abs,(filtered(field),four,six,filtered(field[:,::96]),
                          filtered(field[14:]))))


def evolve(counts, phase, extra):
    sites = 1536
    x = np.arange(sites)*(8*np.pi/sites)
    A,B,C = [np.exp(1j*(x*n/4+phase*np.pi/k))/3
             for n,k in zip(counts,(2,7,3))]
    shots = [s*A+r*B+z*C for z,s,r in product((1,1j),(1,-1),(1,-1))]
    if extra:
        shots.extend([np.exp(1j*np.pi*j/3)*A+(-1)**j*B+C for j in range(6)])
        shots.extend([A+r*B+z*C for z in (1,1j) for r in (1,-1,1,-1)])
    u = np.asarray(shots)
    v = -u/4
    wave_numbers = np.arange(-sites//2,sites//2)/4
    symbol = np.fft.ifftshift(-wave_numbers**2)

    def acc(y,velocity):
        lap = np.fft.ifft(symbol*np.fft.fft(y))
        return lap-velocity/2+(1-np.abs(y)**2)*y

    dt = 1/(16*120)
    for step in range(1,121):
        k1 = acc(u,v)
        v2 = v+dt*k1/2
        k2 = acc(u+dt*v/2,v2)
        v3 = v+dt*k2/2
        k3 = acc(u+dt*v2/2,v3)
        v4 = v+dt*k3
        k4 = acc(u+dt*v3,v4)
        u += dt/6*(v+2*v2+2*v3+v4)
        v += dt/6*(k1+2*k2+2*k3+k4)
        if step in (96,120):
            yield (20 if step == 96 else 16),u


def load(filename, header, columns):
    with (HERE/filename).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        out = {}
        for row in reader:
            key = tuple(map(int,row[:columns]))
            assert key not in out and len(row) == columns+5
            out[key] = tuple(map(float,row[columns:]))
        return out


def check(details):
    factor = inequalities()
    rows = load("releases.csv",
                "a b c phase sites inverse_time real imag lead_real lead_imag error",6)
    tests = load("controls.csv","a b c full four six sites16 lost_sign",3)
    assert len(rows) == 96 and len(tests) == 4
    flags,unclear = {},[]
    controls_expected = ((1,1,1,1,0),(0,1,1,0,0),(0,1,0,0,0),(0,0,0,1,0))

    def decide(key, value, expected):
        if abs(value-CUTOFF) <= EPS:
            unclear.append(key)
        else:
            flags[key] = (value > CUTOFF) == expected

    for j,counts in enumerate(COUNTS):
        for phase in (1,0):
            extra = phase == 0 and j < 4
            for d,field in evolve(counts,phase,extra):
                measured = filtered(field)
                predicted = average(counts,phase,d)
                for size in (1024,2048):
                    key = (*counts,phase,size,d)
                    re,im,x,y,err = rows.pop(key)
                    z = complex(re,im)
                    if not (abs(z-measured) <= EPS and abs(complex(x,y)-predicted) <= EPS
                            and abs(err-abs(predicted-measured)) <= EPS):
                        unclear.append(key)
                        continue
                    decide(key,abs(z),counts[0]+counts[1] == counts[2])
                    flags["clearance",key] = abs(abs(z)-CUTOFF) > 4e-6
                    flags["remainder",key] = err < float(factor/d**4)+EPS
                    if details:
                        print(key,z,"error",err)
                if d == 16 and extra:
                    saved = tests.pop(counts)
                    for i,(value,actual,truth) in enumerate(zip(saved,controls(field),
                                                               controls_expected[j])):
                        if not abs(value-actual) <= EPS:
                            unclear.append((counts,i))
                        else:
                            decide((counts,i),value,truth)
                    if details:
                        print("controls",counts,saved)
    assert not rows and not tests
    print("314 checked 96 release groups and 20 controls. Unresolved",unclear)
    print("Failed predictions",[key for key,passed in flags.items() if not passed])
    assert not unclear


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    check(parser.parse_args().details)
