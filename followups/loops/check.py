"""Second checks, including independent cut counts. No file writes. Use python -B."""
import json
import math
from pathlib import Path
import sys
import numpy as np

from lattice import B, M, K, D, TAU, currents, prepared, contact, probe, literal, local_pair
from experiment import run, relax_for_relay

ROOT=Path(__file__).resolve().parent
data=json.loads((ROOT/'evidence.json').read_text())
saved=json.loads((ROOT/'literal.json').read_text())


def ray(z):
    # Signed intersections with a tilted positive ray, without atan2.
    w=z*complex(.93,-.17)
    v=np.roll(w,-1)
    det=w.real*v.imag-w.imag*v.real
    return int(((w.imag<=0)&(v.imag>0)&(det>0)).sum()-
               ((w.imag>0)&(v.imag<=0)&(det<0)).sum())


def basic():
    assert data['revision']=='Particle Numbers through 677'
    assert data['clock']==dict(B=32,D=1/1024,K=524288,M=16384)
    assert [r['result'][0] for r in saved]==[3,9]
    assert all(r['max_delta']<1e-8 for r in saved)
    for name in ('test-192','test-256','separate','noise-0.002','noise-0.04'):
        for row in data['trials'][name]:
            d=math.gcd(*row['labels'])
            assert row['cuts'][0]==row['phase'][0]==d
            assert row['reuse']==d-2
            assert row['cuts'][1]>D/4
            if 'external' in row and row['external']['status']=='ok':
                assert row['external']['signed']==d
    assert data['ideal']['hits']==data['ideal']['total']==4225
    assert [r['controls']['unsigned'][0] for r in data['controls'][:2]]==[9,9]
    assert data['controls'][6]['controls']['nominal'][0]==0
    for r in data['relay']:
        assert r[-1][-1][1:]==r[-1][-3][1:]==r[3:5]
    # Five-point eigenvalue and exact threshold for disappearance in the analytic profile.
    lam=1-.5*(math.sin(math.pi*6/192)**2+math.sin(math.pi*9/192)**2)
    assert lam**28>2/math.pi>lam**29
    assert data['phase_flow']['fold'][0][1]==[[-3,2,6],[3,-2,3]]
    assert data['phase_flow']['fold'][-1][1]==[[-3,2,3]]
    assert data['phase_flow']['two-zero-pair'][-1][1]==[[-3,-2,1],[3,2,1]]
    assert 256**2*math.exp(-K*.5*math.sin(math.pi/256)**2)<4.71e-13
    assert math.sqrt(1.25/8)+math.sqrt(2)/16<.485
    assert 4*(math.sqrt(.75/(2*math.pi**2))-math.sqrt(2)/16)>.42
    assert 64*(32/M+M/2*math.exp(-8*M*M*math.sin(math.pi/M)**2/4))<.13
    print('Saved nominal, signed, failure and transfer controls agree. Error budget verified.')


def contact_check():
    # Independent sin/cos lookup from integer phase steps, and a ray count.
    n=np.arange(M)
    roots=np.exp(1j*TAU*n/M)
    for a in range(B+1):
        u=roots[(a*n)%M]
        for b in range(a+1):
            v=roots[(b*n)%M]
            z=(D-2)+(u+v).real+1j*(a*u+b*v).imag/B
            assert ray(z)==math.gcd(a,b)
    print('Independent ray counts pass all 561 nonnegative unordered pairs.')


def recurrence():
    # Check transient, nonuniform data where averaging has not finished.
    for name,p,a,b in prepared(96)[:2]:
        g=currents(p)
        for edge_axis in (0,1):
            differences=np.diff(p,axis=edge_axis)
            assert np.max(abs(differences))<.5
        u,s=literal(g,512,33)
        q,r=probe(g,512,33)
        assert abs(s[:2]-q).max()<1e-10 and abs(s[2:]-r).max()<1e-10
        wave=contact(*probe(g))
        assert ray(wave)==math.gcd(a,b)
        # Check periodic transfer against 4096 literal local phase updates.
        v=np.angle(wave)/TAU
        for j in range(4096):
            h=np.roll(v,-1)-v
            h-=np.rint(h)
            v+=.25*(h-np.roll(h,1))
        fast=relax_for_relay(wave,4096)
        assert np.max(abs(np.exp(1j*TAU*v)-np.exp(1j*TAU*fast)))<2e-9
        assert ray(np.exp(1j*TAU*v[::64]))==math.gcd(a,b)
    print('Literal transients and the separate local relay agree with the fast solvers.')


def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            compare(a[k],b[k])
    elif isinstance(a,list):
        for x,y in zip(a,b,strict=True):
            compare(x,y)
    elif isinstance(a,float):
        assert math.isclose(a,b,rel_tol=1e-9,abs_tol=1e-8),(a,b)
    else:
        assert a==b,(a,b)


if __name__=='__main__':
    assert __debug__
    basic()
    contact_check()
    recurrence()
    if '--replay' in sys.argv:
        compare(data,json.loads(json.dumps(run(),allow_nan=False)))
        print('Complete accelerated replay passed.')
    if '--literal' in sys.argv:
        compare(saved,json.loads(json.dumps(local_pair())))
        print('Both full-length local runs passed.')
