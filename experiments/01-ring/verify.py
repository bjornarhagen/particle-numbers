"""Summarize and cross-check the exported numbers. No C compiler required."""
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
n=256
def data(name):
    a=np.loadtxt(HERE/(name+'.csv'),delimiter=',',skiprows=1)
    assert np.isfinite(a).all() and np.array_equal(a[:,0],np.arange(1,1001))
    return a[:,1:]
def show():
    rez=data('resolution')
    kicks=data('kicks')
    force=data('restoring_force')
    for j,name in enumerate(['closed','cut','half']):
        a=data(name)
        m=a[:,3]
        assert np.allclose(m,rez[:,j])
        values=np.unique(np.round(m,4),return_counts=True)
        print(name,dict(zip(values[0].tolist(),values[1].tolist())))
        for N in [256,512]:
            d=rez[:,j+(N==512)*3]
            offset=0.5 if name=="half" else 0.0
            w=np.zeros(len(d)) if name=='cut' else np.rint(d-offset)+offset
            prediction=N*np.sin(2*np.pi*w/N)/(2*np.pi)
            print('  sites',N,'max deviation from predicted lattice readings',max(abs(d-prediction)))
            assert max(abs(d-prediction))<1e-5
        print('  matching trials on finer mesh',np.count_nonzero(abs(m-rez[:,j+3])<.01))
    initial=rez[:,0]
    assert np.allclose(initial,kicks[:,0]) and np.allclose(initial,force[:,0])
    assert np.max(abs(kicks[:,4]-initial))<1e-5
    assert np.max(abs(kicks[:,10]))<1e-5 and np.max(kicks[:,11])<1e-5
    assert np.array_equal(force[:,1]>.02,force[:,2]>.1)
    for w in np.unique(abs(np.round(initial))):
        ix=abs(np.round(initial))==w
        print('Initial |turns|',int(w),'trials',ix.sum(),'nonzero after in-plane kick, free tilt, weak pull',*[int(np.sum(abs(y[ix])>.01)) for y in [kicks[:,4],kicks[:,10],force[:,3]]])
    r=data('random_kick')
    print("Random nudge. Columns give counts for zero, one, two and three twists in either direction.")
    for label,index in [('flat',7),('weak',4),('free',1)]:
        print(label,np.bincount(abs(np.rint(r[:,index])).astype(int),minlength=4))
    assert np.max(abs(r[:,7]-initial))<.01
    assert np.max(abs(r[:,1]))<.01
    assert np.max(abs(r[:,4]-np.sign(initial)*(abs(initial)>.01)))<.01
    print('Resolution differences are finite-grid effects. Compare the plateaus across meshes.')
if __name__=='__main__':show()
