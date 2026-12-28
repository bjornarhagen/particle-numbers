"""Run python -B check.py --replay in this directory. No file writes."""
import ast
import json
import math
from pathlib import Path
import sys
import numpy as np

import model
import trials
import fused
import fused_trials
import continuum

ROOT=Path(__file__).resolve().parent


def same(x,y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:
            same(x[k],y[k])
    elif isinstance(x,list):
        for a,b in zip(x,y,strict=True):
            same(a,b)
    elif isinstance(x,float):
        assert math.isclose(x,y,abs_tol=2e-9,rel_tol=1.e-7),(x,y)
    else:
        assert x==y,(x,y)


def load(module):
    x=json.loads((ROOT/(module.__name__+'.json')).read_text())
    if '--replay' in sys.argv:
        same(x,json.loads(json.dumps(module.run(),allow_nan=False)))
        print('Replayed',module.__name__,flush=True)
    return x


def inspect_math():
    # Syntactic guard only. Human review of the equations remains necessary.
    for file in ('model.py','fused.py'):
        tree=ast.parse((ROOT/file).read_text())
        for obj in ast.walk(tree):
            if not isinstance(obj,ast.FunctionDef) or obj.name=='__init__':
                continue
            for node in ast.walk(obj):
                assert not isinstance(node,(ast.If,ast.IfExp,ast.Compare,ast.While))
                if isinstance(node,ast.Attribute):
                    assert node.attr not in ('angle','sign','where','maximum','minimum','round','rint','argmax')
    # Verify the dyadic argument independently on an exact integer phase grid.
    # Each row is one input sum. Angles here are in twelfths of a turn.
    for k,w in [(0,1),(1,1),(2,0)]:
        vertices=[0,5-3*k,-5,0]
        step=[(v-u+6)%12-6 for u,v in zip(vertices,vertices[1:])]
        assert max(map(abs,step))==5 and sum(step)==12*w
    # Exercise arbitrary independent input rotations, cyclic permutations and scales.
    for x,y in [(0,0),(0,1),(1,0),(1,1)]:
        a,b=trials.alt([x,y],3)
        for i in range(3):
            for j in range(3):
                u=complex(.025,.031)*np.roll(a,i)
                v=complex(-.7,-30)*np.roll(b,j)
                q=fused.gate(u,v)
                assert abs(q[1]-fused.R*(-1j)**(x+y))<1.e-12
                assert fused_trials.ray(q)==1-x*y
                assert trials.winding(model.nand(u,v))==1-x*y
    print('Arithmetic, source guard and phase tests passed.',flush=True)


def main():
    assert __debug__
    inspect_math()
    a=load(trials)
    b=load(fused_trials)
    c=load(continuum)
    assert a['revision']=='Particle Numbers through 677'
    assert b['grid']['pairs']==452**2 and b['grid']['worst']<1.e-12
    for name,n in [('short',2048),('long',256)]:
        j=b[name]
        assert j['n']==j['changed_origin']==j['min32']==n
        for s in ('wire','two','xor'):
            assert j[s]['valid']==n
        k=a['box']['3' if name=='short' else '256']
        assert k['software_hits']==n
        for t in k.values():
            if isinstance(t,dict):
                assert t['depth32']==t['xor']['valid']==t['two']['valid']==n
    for name in ('bounds3','bounds256'):
        k=b[name]
        assert k['max_step']<.455 and k['lower_radius']>.14 and k['error']<.118
    for name in ('ideal','finite','refined'):
        j=b[name]['times']
        assert j['64'][2]==123 and j['128'][2]==j['512'][2]==126
        assert j['512'][-1]<1.e-8
    for name in ('ideal','floor','refined'):
        j=a['trajectories'][name]['times']
        assert j['32'][2]==j['512'][2]==108 and j['512'][-1]<1.e-8
    assert a['trajectories']['blocked']['times']['512'][0:3]==[60,97,88]
    assert a['controls']['3']['unbiased']['undefined']==2
    assert a['controls']['256']['floors']['0.01']['hits']==3
    assert a['transfer']['changed']['hits']==0
    assert a['arithmetic']['one_plus_one']==[1,1,2]
    assert b['challenges']['references'][str(1/3)]['raw']==[1,0,0,0]
    assert b['challenges']['damaged']['hits']==0 and b['challenges']['restored']['hits']==1
    assert b['challenges']['crossed_input']['hits']==0
    for k in ('plus','minus'):
        v=b['arithmetic'][k]
        assert v['correct']['valid']==v['noisy']['valid']==v['reverse']['valid']==1776
        assert v['antipodal']['undefined']==v['overflow']['n']==288
        assert v['overflow']['hits']==0
    assert c['panels']['1'][2]==185 and c['panels']['64'][:4]==[384]*4
    assert c['smooth_counterexample']['winding']==0
    assert c['three']['complex_error']<.019 and c['long']['complex_error']<.016
    print('Margins, circuits, timings, arithmetic and failure controls passed.')


if __name__=='__main__':
    main()
