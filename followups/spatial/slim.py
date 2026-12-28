"""Post-plan finite memory reductions. Replay with python -B slim.py --check."""
import json
from pathlib import Path
import random
import sys
import numpy as np

from receiver import M, TAU, cuts, detector, stationary, read
from cases import all_inputs, grid


def center(a):
    return (a+32) % M - 32


def write_site(a,b,x,y):
    """Only the two step codes and two current codes. Test exact collinearity."""
    a,b,x,y=map(center,(a,b,x,y))
    if a*y != b*x:
        return 65
    step,val=(a,x) if abs(a)>=abs(b) else (b,y)
    return (val if step>=0 else -val) % M


def travel(paths,out):
    """One moving packet on a fixed directed route. Iterate events to simulate it.
    'arrived' stands for the endpoint detector. No counter or time in the packet.
    Each site is visited once. Suspension represents a pause between two events.
    """
    a=b=0
    for edge in paths[0]:
        a=(a+int(edge)) % M
        yield 'row'
    for edge in paths[1]:
        b=(b+int(edge)) % M
        yield 'column'
    x=y=0
    for k in range(M):  # k indexes the physical site, not a detector input
        out[k]=write_site(a,b,x,y)
        x,y=(x+a)%M,(y+b)%M
        yield 'output'
    yield 'arrived'


def recurrence(paths,rng,state=None,order='random'):
    """Static radius-two array. Same finite phase alphabet. No copy track.
    The final input cell doubles as X_1. The two X_0 sites are fixed at zero.
    """
    n=len(paths[0])
    if state is None:
        r=[[rng.randrange(M) for _ in range(n+63)] for _ in range(2)]
        out=[rng.randrange(66) for _ in range(M)]
    else:
        r,out=state
    def get(t,k):
        if k==-1:
            k=M-1
        return r[t][n+k-2] if k else 0
    cells=[(t,k) for t in (0,1) for k in range(n+63)]+[(2,k) for k in range(M)]
    if order=='reverse':
        cells.reverse()
    for _ in range(1 if order=='forward' else n+64):
        if order=='random':
            rng.shuffle(cells)
        for t,k in cells:
            if t==2:
                x,y=get(0,k),get(1,k)
                out[k]=write_site(x-get(0,k-1),y-get(1,k-1),x,y)
            elif k<n:
                r[t][k]=((r[t][k-1] if k else 0)+int(paths[t,k]))%M
            else:
                r[t][k]=(2*r[t][k-1]-(r[t][k-2] if k>n else 0))%M
    return r,out


def emit(out):
    a=np.asarray(out)
    return np.where(a==65,-1.+0j,np.exp(1j*TAU*a/M))


# All scoring, input generation and schedule selection are outside the mechanism.
def check_one(c,out,goal):
    z=emit(out)
    assert read(z)[0]==goal
    assert abs(z-detector(stationary(c))).max()<1.e-10


def run():
    from math import gcd
    rng=random.Random(38192)
    out=[65]*M
    events=[]
    def test(c,goal):
        # The launch resets only the packet. Output memory retains its old data.
        event=list(travel(c,out))
        assert event==['row']*len(c[0])+['column']*len(c[1])+['output']*M+['arrived']
        events.append(len(event)-1)
        check_one(c,out,goal)
        assert recurrence(c,rng,order='forward')[1]==out
    x,y=grid(96)
    distortion=.16*np.cos(TAU*(2*x+y)-.93)+.23*np.sin(TAU*(x-4*y))
    for a in range(-32,33):
        for b in range(-32,33):
            c=cuts(a*x+b*y+distortion)
            test(c,gcd(a,b))
    signed=len(events)
    state=None
    ordered=0
    pair=[]
    for i,(name,p,a,b) in enumerate(all_inputs(192)):
        c=cuts(p)
        test(c,gcd(a,b))
        if i<2:
            pair.append(read(emit(out))[0])
        if i<36 or i>=180:
            state=recurrence(c,rng,state)
            assert state[1]==out
            assert recurrence(c,rng,order='reverse')[1]==out
            ordered+=1
    assert pair==[3,9]
    # Simulate an indefinite stall after a prefix of writes. Resume the packet.
    batch=all_inputs(192)
    c0,c1=[cuts(p) for _,p,_,_ in batch[:2]]
    list(travel(c0,out))
    g=travel(c1,out)
    for _ in range(2*192+17):
        assert next(g)!='arrived'
    stale=read(emit(out))[0]
    assert stale!=9
    assert list(g)==['output']*(M-17)+['arrived']
    check_one(c1,out,9)
    # Corrupt the experiment by swapping the input between the two cuts.
    hybrid=np.stack([c0[0],c1[1]])
    list(travel(hybrid,out))
    mixed=read(emit(out))[0]
    assert mixed==3
    # Independent example of a spurious answer unequal to either source.
    x,y=grid(96)
    left,right=cuts(6*x+5*y),cuts(7*x+9*y)
    list(travel((left[0],right[1]),out))
    false=read(emit(out))[0]
    assert false==3 and gcd(6,5)==gcd(7,9)==1
    # Near and far grid sizes. Include a worst-depth overwrite schedule.
    depths=[]
    for n in (3,256):
        x,y=grid(n)
        k=1 if n==3 else 32
        c=cuts(-k*x+k*y+.11)
        test(c,k)
        assert recurrence(c,rng,order='reverse')[1]==out
        depths.append([n,n+64,events[-1]])
    return dict(signed=signed,prepared=len(batch),agreed_all_sites=len(events),
                ordered_trials=ordered,nine_loop=pair,side_depth_packet=depths,
                pause_after_writes=17,paused_read=stale,resumed_read=9,
                changed_field=[1,1,false])


if __name__=='__main__':
    result=run()
    if '--check' in sys.argv:
        assert __debug__
        assert result==json.loads(Path(__file__).with_name('slim.json').read_text())
        print('Packet, recurrence, ordering and pause checks passed.')
    else:
        print(json.dumps(result,indent=1))
