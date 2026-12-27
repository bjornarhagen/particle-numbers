"""317. Exact proof margins and RK4 on the original damped equation."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
FIELDS = ((3,4,7),(3,7,4),(7,3,4),(0,0,-1),
          (0,0,0),(-7,3,-4),(40,56,96),(-1,-1,-1))
TOL,POWER,CUTOFF = 1e-8,1e-11,121e-12


def exact(details):
    for q in range(1,9):
        valid = []
        for s,r in product(range(q),repeat=2):
            shifts = (s,r,s+r)
            terms = {(i,j,k) for i,j,k in product(range(3),repeat=3)
                     if (shifts[i]+shifts[j]-shifts[k]) % q == 0}
            if terms == {(0,1,2),(1,0,2)}:
                valid.append((s,r))
        assert (not valid if q < 8 else (1,3) in valid)
        if details:
            print("q",q,valid)
    T = F(1,16)
    R = F(17,16)
    B,L = R*R+R**3,R+3*R**2
    assert 1+F(1,64)+B*T**2/2 < R
    assert 1/(1-L*T*T/2) < F(101,100)
    assert (1-T/4)/3-B*T*T/2 > F(1,4)
    E = F(67,10**7)
    assert L*B*T**4/24 < E
    assert (1-3*T/4)/(20**2*108) > F(22,10**6)
    assert T*T/108+E < F(44,10**6)
    small = F(99,100)
    assert 1-(6*T/4)**2/2 > small and 1-(2*T)**2/6 > small
    assert (1-3*T/4)*small**3*T*T/54-E > F(58,10**6)
    assert (1-3*T/4)*small**4*T*T/27-E > F(120,10**6)
    change = (F(3,512)+F(2,1000))*T*T/27+F(101,100)*F(8,10**7)
    assert change < F(2,10**6)
    assert F(87,10)**2+40 < 121 < F(133,10)**2-40


def replay(counts, q=8, third=4, main=False, changed=0, dc=0):
    N = 3072
    x = np.arange(N)*(8*np.pi/N)
    inner = q*x/4
    turns = [k*inner for k in counts]
    if changed:
        turns[0] += np.sin(2*inner)/512
        turns[1] += np.cos(inner)/512
        turns[2] += np.sin(3*inner)/512
    waves = [np.exp(1j*(theta+j*x/4+main*np.pi/h))
             for theta,j,h in zip(turns,(1,3,third),(2,7,3))]
    u = sum(waves)/3+dc+changed*8e-7
    v = -u/4
    weights = 1+changed*np.cos(2*x)/512
    symbol = np.fft.ifftshift(-(np.arange(-N//2,N//2)/4)**2)

    def acc(u,v):
        return np.fft.ifft(symbol*np.fft.fft(u))+(1-abs(u)**2)*u-v/2

    h = 1/(16*240)
    for step in range(1,241):
        a1 = acc(u,v)
        v2 = v+h*a1/2
        a2 = acc(u+h*v/2,v2)
        v3 = v+h*a2/2
        a3 = acc(u+h*v2/2,v3)
        v4 = v+h*a3
        a4 = acc(u+h*v3,v4)
        u += h/6*(v+2*v2+2*v3+v4)
        v += h/6*(a1+2*a2+2*a3+a4)
        if step in (192,240):
            yield (20 if step == 192 else 16),(np.mean(weights*u),np.mean(u[::384]))


def load(file,header):
    with (HERE/file).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        return list(reader)


def check(details):
    exact(details)
    flags,unclear = {},[]
    rows = {}
    for a,b,c,changed,size,d,re,im,power in load(
            "tags.csv","a b c distorted sites inverse_time real imag power"):
        key = tuple(map(int,(a,b,c,changed,size,d)))
        assert key not in rows
        rows[key] = complex(float(re),float(im)),float(power)
    assert len(rows) == 64
    for counts in FIELDS:
        for changed in (1,0):
            for d,(actual,_) in replay(counts,main=True,changed=changed):
                for N in (2048,4096):
                    key = (*counts,changed,N,d)
                    z,p = rows.pop(key)
                    if not (abs(z-actual) <= TOL and abs(p-abs(actual)**2) <= POWER
                            and abs(p-CUTOFF) > POWER):
                        unclear.append(key)
                    else:
                        flags["decision",key] = (p>CUTOFF) == (counts[0]+counts[1] == counts[2])
                        flags["clearance",key] = abs(p-CUTOFF) > 40e-12
                    if details:
                        print(key,z,p)
    assert not rows

    expected = {
        "double":((-1,-1,-1),7,4,0,58e-6,1),
        "match":((40,56,96),7,4,0,50e-6,-1),
        "shift":((-2,-4,-6),8,5,0,0,0),
        "pixels":((0,0,-1),8,4,0,0,0),
        "points":((0,0,-1),8,4,0,120e-6,1),
        "offset":((0,0,-1),8,4,2e-4,150e-6,1),
    }
    for name,a,b,c,q,third,magnitude,power in load(
            "controls.csv","case a b c q third magnitude power"):
        counts,period,tag,dc,limit,sign = expected.pop(name)
        assert tuple(map(int,(a,b,c,q,third))) == (*counts,period,tag)
        mean,point = dict(replay(counts,period,tag,dc=dc))[16]
        actual = abs(point if name == "points" else mean)
        z,p = float(magnitude),float(power)
        if not (abs(z-actual) <= TOL and abs(p-actual**2) <= POWER):
            unclear.append(name)
        elif name == "pixels":
            if abs(p-CUTOFF) <= POWER:
                unclear.append(name)
            else:
                flags[name] = p < CUTOFF
        elif name == "shift":
            flags[name] = z <= TOL and actual <= TOL
        elif abs(z-limit) <= TOL:
            unclear.append(name)
        else:
            flags[name] = (z-limit)*sign > 0
        if details:
            print(name,z,p)
    assert not expected
    print("317 checked 64 readings and six controls. Unresolved",unclear)
    print("Failed predictions",[key for key,result in flags.items() if not result])
    assert not unclear


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details",action="store_true")
    check(parser.parse_args().details)
