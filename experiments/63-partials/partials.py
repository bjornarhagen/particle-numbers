"""Compare string partials and audit interval matches in earlier cloud data."""
from collections import defaultdict
import csv
from itertools import combinations
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
INTERVALS = [("octave",2,1,12),("fifth",3,2,7),("third",5,4,4)]
TARGETS = 1200*np.log2([p/q for _,p,q,_ in INTERVALS])
PLUCK = .11
PICKUP = .125
RATE = 16384
SECONDS = 16


def modes(fundamental, stiffness, count):
    k = np.arange(1,count+1)
    # Unit triangular displacement at rest, truncated to the retained modes.
    weights = 2*np.sin(np.pi*PLUCK*k)/((np.pi*k)**2*PLUCK*(1-PLUCK))
    freq = fundamental*k*np.sqrt((1+stiffness*k*k)/(1+stiffness))
    return k,weights,freq


def projected(fundamental,stiffness,count,order):
    """Sample the motion at 31 interior sites and isolate one spatial mode."""
    k,weights,freq = modes(fundamental,stiffness,count)
    grid=np.arange(1,32)/32
    basis=np.sin(np.pi*np.outer(k,grid))
    detector=np.sin(order*np.pi*grid)/16
    trace=np.empty(SECONDS*RATE)
    for start in range(0,len(trace),RATE):
        t=np.arange(start,start+RATE)/RATE
        coef=weights[:,None]*np.cos(2*np.pi*np.outer(freq,t))
        field=np.einsum("kt,kx->xt",coef,basis)
        trace[start:start+RATE]=np.einsum("x,xt->t",detector,field)
    return trace*np.sin(np.pi*order*PICKUP)


def rate_from_motion(a,b):
    # Estimate the beat from the power of the summed partials only.
    if min(np.max(np.abs(a)),np.max(np.abs(b)))<1e-10:
        return None
    power=(a+b)**2
    windows=np.lib.stride_tricks.sliding_window_view(power,1025)[::128]
    smooth=np.einsum("jk,k->j",windows,np.hanning(1025))/512
    if np.ptp(smooth)<1e-5*np.mean(smooth):
        return 0.
    size=65536
    block=(smooth-smooth.mean())*np.hanning(len(smooth))
    spectrum=np.abs(np.fft.rfft(block,n=size))
    j=np.argmax(spectrum)
    return j*(RATE/128)/size


def beat_rows():
    for name,p,q,steps in INTERVALS:
        for tuning,ratio in (("simple",p/q),("equal",2**(steps/12))):
            for count,B in ((12,0.),(12,.0004),(1,0.)):
                lower,upper=220.,220*ratio
                a=projected(lower,B,count,p)
                b=projected(upper,B,count,q)
                f=p*lower*math.sqrt((1+B*p*p)/(1+B)) if count>=p else None
                g=q*upper*math.sqrt((1+B*q*q)/(1+B)) if count>=q else None
                yield (name,tuning,p,q,steps,count,B,lower,upper,f,g,np.max(abs(a)),np.max(abs(b)),
                       abs(f-g) if f and g else None,rate_from_motion(a,b))


def load(name):
    with (HERE/name).open() as file:
        for row in csv.DictReader(file):
            yield {k:float(v) if v else None for k,v in row.items()}


def clouds():
    sets=defaultdict(dict)
    for r in load("modes.csv"):
        if r["frequency"]:
            key="mode",r["h"],r["width"],r["dt"]
            sets[key][r["w"]]=r["frequency"]
    primary=sets["mode",1/32,128,.0125]
    for r in load("trials.csv"):
        if r["kick"]==.0002 and r["w"] in primary:
            key="trace",r["h"],r["width"],r["dt"]
            sets[key][r["w"]]=r["frequency12"]
    return sets,primary


def compare(sets):
    for key,values in sets.items():
        for (w1,f),(w2,g) in combinations(sorted(values.items(),key=lambda item:item[1]),2):
            cents=1200*math.log2(g/f)
            i=int(np.argmin(abs(TARGETS-cents)))
            name,p,q,_=INTERVALS[i]
            mismatch=abs(p*f-q*g)
            delta=cents-TARGETS[i]
            yield (*key,w1,w2,f,g,g/f,cents,name,delta,int(abs(delta)<=5),mismatch,
                   mismatch*16000/(2*math.pi) if key[0]=="trace" else None)


def nulls(primary):
    x=np.array(sorted(primary))
    y=1200*np.log2([primary[w] for w in x])
    boundaries=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]]
    rng=np.random.Generator(np.random.PCG64(63))
    draws=rng.uniform(boundaries[:-1],boundaries[1:],size=(10000,len(x)))
    jittered=np.interp(draws,x,y)
    i,j=np.triu_indices(len(x),1)
    offsets=(np.arange(10000)+.5)*.02-100
    fixed=np.abs(y[j]-y[i])
    for label,differences in (("jitter",np.abs(jittered[:,j]-jittered[:,i])),
                              ("shift",fixed[None,:]-offsets[:,None])):
        distance=np.min(np.abs(differences[:,:,None]-TARGETS),axis=2)
        for index,(n,d) in enumerate(zip((distance<=5).sum(axis=1),distance.min(axis=1))):
            yield label,index,offsets[index] if label=="shift" else None,n,d


def write(name,columns,rows):
    with (HERE/name).open("w",newline="") as file:
        out=csv.writer(file,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def main():
    sets,primary=clouds()
    write("beats.csv","interval tuning p q steps count B lower upper lower_partial upper_partial "
          "lower_amplitude upper_amplitude predicted measured",beat_rows())
    write("comparisons.csv","source h width dt w_lower w_upper lower upper ratio cents nearest "
          "delta match mismatch cycles",compare(sets))
    write("nulls.csv","control index shift matches closest",nulls(primary))


if __name__=="__main__":
    main()
