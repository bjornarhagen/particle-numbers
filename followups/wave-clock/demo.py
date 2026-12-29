"""Four readings of one wave. Run python3 -B demo.py or demo.py 2 -1 0 1.

This script prepares the wave from integers. The observer receives only the
complex launch samples. The theorem and continuous gap argument are in the
file MATH.md. Standard Python 3.9+, no dependencies or file writes.
"""
import sys
from cmath import exp, phase
from math import tau
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")

WAITS = (1, 3, 5, 7)
SIDE = 48   # samples per straight leg of a local control path

def arrow(turns):
    return exp(1j * tau * turns)

def prepare(numbers):
    """Numbers choose the strips to write. Return the ring in spatial order."""
    strips = [[] for _ in range(8)]
    for p, signed_count in zip(WAITS, numbers):
        left, right = (p-5)/16, (p-3)/16
        path = [(0,0), (left,0), (left,3/16), (right,3/16), (right,0), (0,0)]
        if signed_count < 0:
            path.reverse()
        for _ in range(abs(signed_count)):
            for (w,r), (v,s) in zip(path, path[1:]):
                for step in range(SIDE):
                    t = step / SIDE
                    angle, offset = w+(v-w)*t, r+(s-r)*t
                    a, b = arrow(angle+offset), arrow(angle-offset)
                    for strip, value in zip(strips, (a,1,a,1,b,1,b,1)):
                        strip.append(value)
    return [x for strip in strips for x in strip] or [1]*8

def evolve(wave, p):
    """Wait p/16 of a revival using the exact eight-shift rule for odd p."""
    if p == 0:
        return wave
    factors = [sum(arrow((j*k - p*k*k)/16) for k in range(16))/16
               for j in range(0,16,2)]
    width = len(wave)//8
    return [sum(c*wave[i-j*width] for j,c in enumerate(factors))
            for i in range(len(wave))]

def observe(wave):
    """Follow the tip from sample to sample. Include the closing segment."""
    gap = min(map(abs,wave))
    if gap < 1e-9:
        raise ValueError("Amplitude too small for this demonstration")
    result = sum(phase(b/a) for a,b in zip(wave,wave[1:]+wave[:1]))/tau
    return round(result),gap

def demo(numbers):
    wave = prepare(numbers)
    print("Spatial samples",len(wave))
    print("Time     Winding   Sampled minimum amplitude")
    for p in (0,)+WAITS:
        winding,gap = observe(evolve(wave,p))
        print(f"{str(p)+'/16':<8} {winding:>7}   {gap:.6f}")
        assert winding == (numbers[WAITS.index(p)] if p else 0)

def selftest():
    # A complete loop returns to one at every sector boundary. Hence the
    # net signed turns add across non-overlapping slots at these waits.
    lookup = {}
    for j in range(4):
        for sign in (-1,1):
            wave = prepare([sign if k==j else 0 for k in range(4)])
            readings = [observe(evolve(wave,p)) for p in (0,)+WAITS]
            assert min(g for w,g in readings) > .3065
            lookup[j,sign] = [w for w,g in readings]
    count = 0
    for numbers in product(range(-2,3),repeat=4):
        output = [sum(abs(v)*lookup[j,1 if v>0 else -1][k]
                      for j,v in enumerate(numbers)) for k in range(5)]
        assert output == [0,*numbers]
        count += 1
    print(count,"combinations checked by concatenation")
    for numbers in ((0,0,0,0),(1,-1,2,0),(-2,2,-2,2),(2,0,0,-1)):
        demo(numbers)

if __name__ == '__main__':
    if sys.argv[1:] == ['--test']:
        selftest()
    elif len(sys.argv)==1:
        demo((1,-1,2,0))
    else:
        values = tuple(map(int,sys.argv[1:]))
        if len(values)!=4 or sum(map(abs,values))>128:
            raise SystemExit("Use four signed integers, at most 128 total turns in this demo.")
        demo(values)
