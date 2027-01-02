"""Independently scan all good pixels with a vector-free linear search and rational model."""
from hashlib import sha256
from math import sqrt
from fractions import Fraction as F
import struct
import sys
from optical_prediction import SOURCES, select, synthetic, errors


def spectra(data):
    # Parse the two headers at FITS block boundaries and read three columns directly.
    pos = 0
    for _ in range(2):
        info = {}
        while True:
            line = data[pos:pos+80].decode("ascii")
            pos += 80
            if line.startswith("END "):
                break
            if line[8:10]=="= ":
                info[line[:8].strip()] = line[10:].split("/")[0].strip().strip("'").strip()
        pos = (pos+2879)//2880*2880
    assert [info["TTYPE"+str(i)] for i in (1,2,6)] == ["WAVELENGTH","FLUX","DATAQUAL"]
    assert int(info["NAXIS1"])==30
    rows = []
    for i in range(int(info["NAXIS2"])):
        x,y,flag = struct.unpack_from(">df12xh",data,pos+30*i)
        if 3700<=x<=7000 and flag==1:
            rows.append((x,y))
    return rows


def linear(xy,h=.01):
    peaks = []
    for x,y in xy:
        if 3810<=x<=5150 or 6300<=x<=6800:
            a,b = (min(xy,key=lambda u:abs(u[0]-v))[1] for v in (x*(1-h),x*(1+h)))
            peaks.append((y/(a+b),x))
    top = [min(t for t in peaks if t[1]>=6300)[1]]
    pool = [t for t in peaks if t[1]<=5150]
    for _ in range(5):
        w = min(pool)[1]
        top.append(w)
        pool = [t for t in pool if abs(t[1]-w)>=w*.008]
    return sorted(top,reverse=True)


def verify(xy):
    w = linear(xy)
    assert w==select(xy)
    # lambda_n / lambda_3 = 5 n^2 / (9 (n^2 - 4))
    e = [float(F(5*n*n,9*(n*n-4))*F(w[0])/F(x)-1) for n,x in enumerate(w[1:],4)]
    assert max(abs(a-b) for a,b in zip(e,errors(w)))<1e-14
    return sqrt(sum(x*x for x in e)/5)


if __name__ == "__main__":
    if sys.argv[1:]==["--fits"]:
        data = sys.stdin.buffer.read(2000001)
        name,count = SOURCES[sha256(data).hexdigest()]
        print(name,"independent rms percent",f"{100*verify(spectra(data)):.6f}")
    else:
        assert len(sys.argv)==1
        w = synthetic()
        assert verify(w)<.0025
        assert verify([(x,100*y) for x,y in w])<.0025
        print("independent fixture, changed units and rational predictions checked")
