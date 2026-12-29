"""Check the full sample array for every setting of the four-wait explorer.
Uses demo.py for launch preparation only. Requires NumPy.
"""
from itertools import product
import numpy as np
from demo import prepare
if not __debug__:
    raise RuntimeError("Run without -O")

clocks=np.array([0,1,3,5,7])
minimum=1.
count=0
for labels in product(range(-2,3),repeat=4):
    x=np.asarray(prepare(labels))
    assert np.max(abs(abs(x)-1))<1e-12
    # The all-flat eight-sample case has only a DC component.
    assert len(x)%16==0 or np.all(x==1)
    # Advance each spatial Fourier mode, without sector weights or a sign lookup.
    raw=np.arange(x.size)
    k=np.where(raw>x.size//2,raw-x.size,raw)
    multipliers=np.exp((-2j*np.pi/16)*((clocks[:,None]*k**2)%16))
    y=np.fft.ifft(multipliers*np.fft.fft(x),axis=-1)
    minimum=min(minimum,float(abs(y).min()))
    increments=np.angle(np.roll(y,-1,axis=1)*np.conjugate(y))
    total=increments.sum(axis=1)/(2*np.pi)
    assert np.max(abs(total-[0,*labels]))<1e-9
    count+=1
assert minimum>.3065
print(count,'launches',len(clocks)*count,'whole sampled curves')
print('minimum amplitude across all samples',round(minimum,7))


# Separate eighths example in MATH.md, including a two-turn carrier.
knots=np.array([[0,0],[0,1],[1,1],[1,0],[0,0]])/4
width=256
parts=[]
for a,b in zip(knots,knots[1:]):
    parts.append(a+(b-a)*np.arange(width)[:,None]/width)
h,w=np.tile(np.concatenate(parts), (3,1)).T
lift=np.concatenate((w/2+h,-w/2+h,w/2-h,-w/2-h))
j=np.arange(len(lift))
u=np.exp(2j*np.pi*(2*j/len(lift)+lift))
labels=[]
for p in (0,1,2,3):
    z=np.fft.ifft(np.fft.fft(u)*np.exp((-2j*np.pi/8)*((p*j*j)%8)))
    if min(abs(z))<1e-10:
        labels.append(None)
    else:
        labels.append(round(np.sum(np.angle(np.roll(z,-1)*np.conjugate(z)))/(2*np.pi)))
print('eighth steps, None for sampled zero',labels)
assert labels==[2,5,None,-1]

print('PASS')
