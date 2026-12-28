"""Read-only checks of both numerical and exact evidence. Run with -B."""
import json
import math
from pathlib import Path
import sys
import numpy as np

import audit
import experiment
from cases import all_inputs, prepared
from receiver import TAU, cuts, detector, stationary

ROOT=Path(__file__).resolve().parent


def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for key in a:
            compare(a[key],b[key])
    elif isinstance(a,list):
        for i,j in zip(a,b,strict=True):
            compare(i,j)
    elif isinstance(a,float):
        assert math.isclose(a,b,abs_tol=1.e-9,rel_tol=1.e-8),(a,b)
    else:
        assert a==b,(a,b)


def check():
    d=json.loads((ROOT/'evidence.json').read_text())
    a=json.loads((ROOT/'audit.json').read_text())
    assert d['revision']=='Particle Numbers through 677'
    compare(a,json.loads(json.dumps(audit.run())))
    assert a['pilot']['hits']==a['pilot']['total']==204
    assert a['exact']['total']==4225
    assert [r[0] for r in a['unsigned']]==[9,9]
    # A tilted ray count, independent of the angular winding evaluator.
    for name,p,m,n in all_inputs(192):
        u=detector(stationary(cuts(p)))*(.919-.331j)
        v=np.roll(u,-1)
        s=(u.conj()*v).imag
        count=((u.imag<=0)&(v.imag>0)&(s>0)).sum()-((u.imag>0)&(v.imag<=0)&(s<0)).sum()
        assert count==math.gcd(m,n)
    print('Exact edge proof, pilots, seam and ray counts passed.')
    g=d['grids']
    assert [g['grid-'+str(n)]['hits'] for n in (24,48,96,192,256)]==[12,17,25,36,36]
    assert [g['noise-'+str(n)]['hits'] for n in (.002,.04,.12,.25)]==[36,36,30,10]
    assert [g['grid-192']['rows'][k][4] for k in (0,1)]==[3,9]
    assert g['separable']['hits']==144 and g['fresh']['hits']==24
    e=d['exhaustive']
    assert e['sizes']['65']['hits']==e['further']['relay']['hits']==e['further']['tree']['hits']==4225
    assert e['sizes']['64']['undefined']==256
    assert e['threshold']['1.01']['hits']==1641
    assert e['gain']['0.01']['hits']==4225
    assert e['per_link']['0.0002']['hits']==3446
    assert e['quantization']['7']['carrier']['hits']==4097
    assert e['quantization']['8']['carrier']['hits']==4225
    assert len(d['async_cases'])==60
    assert all(r[4:7]==[r[3]]*3 and r[7]<1e-10 for r in d['async_cases'])
    tr=d['transient']
    for s in ('uniform','mixed','blank','coarse','finer'):
        assert tr[s]['424']['hits']==60 and tr[s]['424']['output_error']<.001
    assert tr['slow']['424']['hits']==5 and tr['slow']['2120']['hits']==60
    assert tr['blocked']['424']['hits']==17
    print('Saved timing, calibration, input challenges and transfer counts passed.')
    if '--replay' in sys.argv:
        compare(d,json.loads(json.dumps(experiment.run(),allow_nan=False)))
        print('Full deterministic replay passed.')


if __name__=='__main__':
    assert __debug__
    check()
