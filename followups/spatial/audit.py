"""Checks by independent arithmetic plus the optional travelling-reference experiment."""
import itertools
import json
import math
import numpy as np
from cases import prepared, all_inputs, grid
from receiver import M, TAU, detector, stationary, cuts, winding, read


def relative_input(square):
    # Compare neighboring arrows with no shared ray. An arbitrary constant
    # rotation of either track cancels. The fractional launch uses real angles.
    x=np.stack([square[:,0],square[0,:]])
    u=np.exp(1j*TAU*x)
    return np.angle(np.roll(u,-1,axis=1)*u.conj())/TAU


def with_pilots(c,angles):
    # Feed-forward equilibrium with a different unit anchor on each track.
    # The parallel pilot carries the same anchor by copying across each link.
    v=stationary(c,anchor=angles)
    r=np.empty_like(v)
    r[...,0]=v[...,0]
    for j in range(1,M):
        r[...,j]=r[...,j-1]
    return detector(v*r.conj())


def exact_box():
    # Check without trigonometry. Coordinates on the output are in 130ths
    # of a turn. Use the geometric nearest-return formula independently of
    # the local determinant. An antipodal edge would signal ambiguity.
    aa,bb=np.indices((65,65)).reshape(2,-1)-32
    d=np.gcd(aa,bb)
    L=np.maximum(abs(aa),abs(bb))
    j=np.arange(M)
    q=(d[:,None]*j+M//2)//M
    diff=d[:,None]*j-q*M
    speed=L//np.maximum(d,1)
    linear=2*speed[:,None]*diff
    z=np.where(abs(linear)<=M,linear,M)
    edge=(np.roll(z,-1,axis=1)-z+M)%(2*M)-M
    assert np.max(abs(edge))==64
    assert np.array_equal(edge.sum(axis=1),d*2*M)
    # Physical inputs for the independent check use sinusoidal ripples and
    # only the two incident rows. No labels are sent into the reader.
    x=np.arange(96)/96
    p=aa[:,None]*x+.3*np.sin(3*TAU*x)
    r=bb[:,None]*x+.4*np.cos(2*TAU*x)-.4
    v=np.exp(1j*TAU*np.stack([p,r],axis=1))
    ci=np.angle(np.roll(v,-1,axis=2)*v.conj())/TAU
    trial=with_pilots(ci,[.3748,-.1937])
    err=np.max(abs(trial-np.exp(1j*TAU*z/(2*M))))
    assert err<1e-10
    return dict(total=len(aa),max_abs_edge=int(abs(edge).max()),pilot_max_error=float(err))


def hold():
    rows=all_inputs(192)
    old=np.stack([cuts(p) for name,p,a,b in rows])
    new=np.stack([relative_input(p) for name,p,a,b in rows])
    targets=np.array([math.gcd(a,b) for _,p,a,b in rows])
    first=detector(stationary(old))
    second=with_pilots(new,[.49,-.224])
    w,r=winding(second)
    assert abs(first-second).max()<1e-10
    return dict(total=len(rows),hits=int(((r>1e-8)&(w==targets)).sum()),
                max_wave_error=float(np.max(abs(first-second))))


def bounds():
    # A conservative Poisson-tail estimate, first omitted term plus a
    # geometric envelope, independent of the time-step integrator.
    h=416.
    Q=math.exp(-h+320*math.log(h)-math.lgamma(321))/(1-320/h)
    total=132*Q
    assert total<.0001
    e=math.asin(total)/TAU
    assert 3*e<1/(2*M)
    out=2*math.sin(math.pi*e)+2*math.exp(-8)
    assert out<math.sin(math.pi/(2*M))
    return dict(late_carrier_bound=total,output_bound=out,
                chord=math.sin(math.pi/(2*M)),low_gain=4095/4096,high_gain=65/64)


def unsigned():
    return [read(detector(stationary(abs(cuts(p))))) for name,p,a,b in prepared(192)[:2]]


def seam():
    # Input and carrier error attacks specified separately.
    a,b=31,32
    x,y=grid(96)
    c=cuts(a*x+b*y+.19)
    test=[(t,read(detector(stationary(c),level=t))) for t in (.49,.51,1.01)]
    assert [row[1][0] for row in test]==[1,1,3]
    c=cuts(32*x+32*y+.19)
    gains=[(t,read(detector(stationary(c,twist_gain=t)))) for t in
           (4095/4096-.000001,4095/4096,4095/4096+.000001)]
    assert [row[1][0] for row in gains]==[31,None,32]
    # One pair of output errors, opposite and exactly at the edge limit.
    z=detector(stationary(c))
    tests=[]
    for delta in (1/260-1e-6,1/260,1/260+1e-6):
        w=z.copy()
        w[:2]*=np.exp(1j*TAU*np.array([-delta,delta]))
        tests.append([delta,read(w)])
    assert [t[1][0] for t in tests]==[32,None,31]
    return dict(close=test,gain=gains,edge=tests)


def run():
    return dict(unsigned=unsigned(),exact=exact_box(),pilot=hold(),bounds=bounds(),adversarial=seam())


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
