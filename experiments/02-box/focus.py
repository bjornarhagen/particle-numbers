"""High-resolution replay of the isolated weak-kick event, trial 5."""
from study import *
def capture(n,strict=False):
    b=Box(FIRST,n,1.8,1.) if strict else Box(FIRST+4,n,.6)
    # The crop is taken AFTER evolving the full domain. It is for tracing only.
    lo=np.array([1.,13.,4.5]);hi=np.array([6.,18.,9.5])
    if strict:lo=np.array([19.,21.5,9.]);hi=lo+6
    ij=np.rint(lo/b.h).astype(int)
    stop=ij+np.rint((hi-lo)/b.h).astype(int)
    crop=tuple(slice(a,c) for a,c in zip(ij,stop))
    start,end=(1.,3.6) if strict else (2.4,6.)
    times=np.arange(round(start/b.dt),round(end/b.dt)+1)*b.dt
    movie=np.array([b.at(t)[(slice(None),)+crop].copy() for t in times])
    prefix='strict' if strict else 'clip'
    np.savez(HERE/f'{prefix}{n}.npz',movie=movie,lo=ij*b.h,times=times,h=b.h)
    print('Clip',n,movie.shape,flush=True)
if __name__=='__main__':
    build()
    for strict in [False,True]:
        for n in (64,128,256):capture(n,strict)
