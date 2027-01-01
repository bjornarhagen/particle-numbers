"""Test signed pulse families at the sharper calibration without any preset table."""
from itertools import product
from math import isqrt
from travelling import solve


def calibrate(L,N):
    return max(16*L,1+isqrt((33+8*L)*N**(L+1)-1))


def trial(n,inputs,N):
    D=calibrate(len(inputs)-1,N)
    gain=N**len(inputs)
    normalized=solve(n,1/D,[v/N for v in inputs])[2]*gain
    target=1
    for v in inputs:
        target*=v
    assert round(normalized)==target
    return normalized-target


def main():
    print("3, -2, 2, inverse coupling",calibrate(2,3))
    for n in (32,64,128,256):
        print("mesh and scaled signed reading",n,
              f"{trial(n,(3,-2,2),3)-12:.9f}")
    deviations=[abs(trial(48,p,2)) for p in product(range(-2,3),repeat=3)]
    print("signed input triples, mesh 48, max absolute discrepancy",
          len(deviations),f"{max(deviations):.8f}")
    for n in (32,64,128,256):
        val=solve(n,1/16,[1,1,1],timing=[2,0])[2]
        print("reversed order, mesh, leakage, mesh-squared leakage",
              n,f"{val:.10f}",f"{val*n*n:.6f}")
        assert abs(val)<1/n**2


if __name__=="__main__":
    main()
