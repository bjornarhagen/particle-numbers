"""Separate continuous-space extension. Stationary transport by midpoint panels.
Only a local current and complex product are used in the propagator.
The simulations do not time step the heat equation or sample singular transients.
"""
import json
import math
import numpy as np
from model import TAU,power
from fused import output
from trials import score,waves,alt
from fused_trials import ray


def rotation(z,count,d):
    # The local coordinate runs 0..1 on each polygon side. Midpoint integration.
    t=(np.arange(count)+.5)/count
    v=(np.roll(z,-1,axis=-1)-z)[...,None]
    w=z[...,None]+v*t
    omega=(w.conj()*v).imag/(power(w)+d*d)
    return np.prod(np.exp(.25j*omega/count),axis=(-2,-1))


def gate(x,y,count,d):
    return output(rotation(x,count,d)*rotation(y,count,d),x.shape[-1])


def bound(n,d):
    low=.5*math.cos(.49*math.pi)
    phase=2*n*.49/4*d*d/(low*low+d*d)
    return dict(chord=low,phase=phase,complex_error=TAU*phase)


def run():
    rng=np.random.default_rng(853225)
    a,b,c=np.indices((2,2,2)).reshape(3,-1).repeat(48,axis=1)
    x,y,z=[waves(v,3,rng) for v in (a,b,c)]
    for p,k in [(x,a),(y,b),(z,c)]:
        p[::48]=alt(k[::48],3)
    data={}
    for count in (1,2,4,8,16,32,64,128,256,512):
        link=gate(x,y,count,.001)
        end=gate(link,z,count,.001)
        target=1-a*b
        r=score(link,target)
        q=score(end,1-target*c)
        assert (ray(link)==target).sum()==r['hits']
        assert (ray(end)==1-target*c).sum()==q['hits']
        data[str(count)]=[r['hits'],r['valid'],q['hits'],q['valid'],
                          float(abs(rotation(x,count,.001)-1j**a).max())]
    # Equal and opposite circular turns with different radii.
    # Radial connectors have zero angular current. Both inputs have winding zero.
    # This is outside the bounded total-variation polygon promise.
    d=.001
    repeat=1000000
    residual=repeat*(1/(1+d*d)-4/(4+d*d))
    miss=output(np.array([np.exp(1j*TAU*residual/4)]),3)
    return dict(n=len(a),panels=data,three=bound(3,.001),long=bound(256,.0001),
                smooth_counterexample=dict(formal_phase=residual,winding=int(ray(miss)[0])))


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
