"""Audit saved shell measurements. Independent counts, products and Green functions."""
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import product
from math import pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
T = np.arange(97)/4
NODES,WEIGHTS = np.polynomial.legendre.leggauss(80)
S = (NODES+1)*T[:,None]/2


def close(a,b,atol=1e-10):
    np.testing.assert_allclose(a,b,atol=atol,rtol=2e-11)


def counts():
    # Coefficients of the product of the one-axis generating polynomials.
    ring = np.bincount(np.arange(-12,13)**2,minlength=161)
    rect = np.convolve(ring,np.bincount(2*np.arange(-12,13)**2))
    square = np.convolve(ring,ring)
    cube = np.convolve(ring,square)
    labels = np.zeros(161,dtype=int)
    labels[[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,
            67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157]] = 1
    data = np.loadtxt(HERE/"lattice.csv",delimiter=",",skiprows=1)
    expected = np.column_stack([np.arange(161),labels,ring,square[:161],cube[:161],rect[:161]])
    assert np.array_equal(data,expected[1:])
    assert (square[:161][(labels==1)&(np.arange(161)%4==1)]==8).all()
    assert (square[:161][(labels==1)&(np.arange(161)%4==3)]==0).all()
    return square


def schedule(square):
    full = {5,9,13,17,25,29,37,41,45,53,61,65,73,85,89,97,101,109,113,
            117,125,137,145,149,153,157}
    assert all(square[n] for n in full)
    cases = {(n,n,"full") for n in full}
    cases |= {(n,n,"random") for n in [5,13,65,137]}
    cases |= {(n,65,"full") for n in [5,13,17,45,65,117,137,153]}
    cases |= {(65,65,"copy5"),(65,65,"copy13")}
    refine = {(n,n,"full") for n in [5,13,45,65,137,153]}
    refine |= {(n,n,"random") for n in [65,137]}
    refine |= {(65,65,"copy5"),(65,65,"copy13")}
    return {(*case,A,grid) for case,A in product(cases,[.003,.20])
            for grid in (["main","time","fine"] if case in refine else ["main"])}


@lru_cache(None)
def field(n,kind):
    # Construct the launch with real cosines. For copies, select directions by
    # requiring integral coordinates under the inverse rotation and scaling.
    points = [(a,b) for a,b in product(range(-12,13),repeat=2)
              if a*a+b*b==n and (a,b)>(0,0)]
    if kind=="copy5":
        points = [(a,b) for a,b in points if (2*a+3*b)%13==(2*b-3*a)%13==0]
    elif kind=="copy13":
        points = [(a,b) for a,b in points if (a+2*b)%5==(b-2*a)%5==0]
    rng = np.random.default_rng(84)
    phases = 2*pi*rng.random(len(points)) if kind=="random" else np.zeros(len(points))
    x,y = np.indices((64,64))*2*pi/64
    f = sum(np.cos(a*x+b*y+phase) for (a,b),phase in zip(points,phases,strict=True))
    f *= sqrt(2/len(points))
    r = 2*len(points)
    close([np.mean(f),np.mean(f*f),np.mean(f**4)],[0,1,3-3/r])
    source = np.fft.fftshift(np.fft.fft2(f*f))/f.size
    values = {(a-32,b-32):source[a,b] for a,b in zip(*np.nonzero(abs(source)>1e-10))}
    assert len(values)==1+r*r//2
    return r,f[0,0],values


@lru_cache(None)
def response(n,D,q2):
    # Solve with the retarded Green function by quadrature instead of using
    # the generator's difference of cosines. Include the initially static mean.
    nu = sqrt(2+q2/D)
    omega = sqrt(2+n/D)
    integrand = np.sin(nu*(T[:,None]-S))/nu*(np.sin(omega*S)/omega)**2
    return -1.5*T*np.sum(WEIGHTS*integrand,axis=1)


def tables():
    with (HERE/"trials.csv").open() as f:
        trials = list(csv.DictReader(f))
    traces = np.loadtxt(HERE/"traces.csv",delimiter=",",skiprows=1).reshape(len(trials),97,10)
    channels = np.loadtxt(HERE/"channels.csv",delimiter=",",skiprows=1)
    assert np.isfinite(traces).all() and np.isfinite(channels).all()
    assert channels.shape[1]==13
    assert (traces[:,:,0]==np.arange(len(trials))[:,None]).all()
    assert (traces[:,:,1]==T).all() and (traces[:,0,3:]==0).all()
    assert (traces[:,:,5:]>=0).all() and (channels[:,5:7]>=0).all()
    records = defaultdict(list)
    for row in channels:
        assert (row[:3]==np.round(row[:3])).all() and 0<=row[0]<len(trials)
        records[int(row[0])].append(row)
    return trials,traces,records


def check_job(row,trace,data,key):
    n,D,kind,A,grid = key
    r,f0,source = field(n,kind)
    omega = sqrt(2+n/D)
    assert int(row["r"])==r and float(row["dt"])==(1/16 if grid=="main" else 1/32)
    assert int(row["cut2"])==(36 if grid=="fine" else 16)*max(n,D)
    assert int(row["side"])**2>16*int(row["cut2"])
    close(float(row["omega"]),omega)
    energy,origin,mean,off,low,extra,pred,err = trace[:,2:].T
    assert ((extra<=off+1e-13)&(low<=off+1e-13)).all()
    close(energy[0],A*A/2)
    close(float(row["drift"]),max(abs(energy*2/A**2-1)))
    assert abs(energy[-1]*2/A**2-1)<.001
    qs = [(int(a),int(b)) for a,b in data[:,1:3]]
    assert len(source)==len(qs) and set(source)==set(qs)
    F = np.array([source[q] for q in qs])
    close(F,data[:,3]+1j*data[:,4])
    q2 = np.array([a*a+b*b for a,b in qs])
    nz = q2!=0
    small = nz & (4*q2<=n)
    assert not (q2==n).any()
    H = np.array([response(n,D,s) for s in q2])*F[:,None]
    close(pred,np.sum(abs(H[nz])**2,axis=0))
    close([sum(off-extra),sum(err-extra)],[sum(data[nz,5]),sum(data[nz,6])])
    assert -1e-10<=sum(low)-sum(data[small,5])<=sum(extra)+1e-10
    close(data[~nz,5],[sum(mean**2)])
    close(data[~nz,6],[sum(abs(mean-H[~nz][0])**2)])
    sample = [4,32,96]
    z = data[:,7::2]+1j*data[:,8::2]
    close(z[~nz][0],mean[sample])
    close(np.sum(abs(z[nz])**2,axis=0),(off-extra)[sample])
    close(np.sum(abs(z[nz]-H[nz][:,sample])**2,axis=0),(err-extra)[sample])
    unreported = low[sample]-np.sum(abs(z[small])**2,axis=0)
    assert min(unreported)>-1e-10 and max(unreported-extra[sample])<1e-10
    opposite = {q:i for i,q in enumerate(qs)}
    j = [opposite[-a,-b] for a,b in qs]
    close(z,z[j].conj())
    close(data[:,5:7],data[j,5:7])
    if A==.003:
        # A separate physical-space reading, including the driven shell.
        first = f0*np.sin(omega)/(A*omega)
        close(origin[4],first+sum(H[:,4]).real,.10)
    close([float(row[m]) for m in ("rms","predicted","error","B","expected_B","extra")],
          [sqrt(np.mean(off)),sqrt(np.mean(pred)),sqrt(sum(err)/sum(pred)),
           sum(low)/sum(off),np.sum(abs(H[small])**2)/sum(pred),sum(extra)/sum(off)])


def check():
    todo = schedule(counts())
    trials,traces,records = tables()
    by_key = {}
    assert len(todo)==len(trials)==118
    for i,r in enumerate(trials):
        assert int(r["id"])==i
        key = (int(r["shell"]),int(r["D"]),r["launch"],float(r["A"]),r["grid"])
        todo.remove(key)
        check_job(r,traces[i],np.asarray(records[i]),key)
        by_key[key] = i
    assert not todo
    decisions(trials,traces,by_key)


def decisions(trials,traces,by_key):
    def read(k,m):
        return float(trials[by_key[k]][m])

    for A in [.003,.20]:
        for src,n,kind in [(5,45,"full"),(13,117,"full"),(17,153,"full"),
                           (5,65,"copy5"),(13,65,"copy13")]:
            a,b = (src,src,"full",A,"main"),(n,n,kind,A,"main")
            close(read(a,"B"),read(b,"B"),1e-8)
            ta,tb = traces[by_key[a]],traces[by_key[b]]
            assert np.max(abs(ta[:,3:5]-tb[:,3:5]))<1e-8
            assert np.max(abs(np.sqrt(ta[:,5])-np.sqrt(tb[:,5])))<1e-8
    for n in [5,13,65,137]:
        a,b = (n,n,"full",.003,"main"),(n,n,"random",.003,"main")
        close(read(a,"expected_B"),read(b,"expected_B"))
        assert abs(read(a,"B")-read(b,"B"))<.01
    assert read((13,13,"full",.003,"main"),"B")-read((5,5,"full",.003,"main"),"B")>.10
    weak = [k for k in by_key if k[3]==.003]
    strong = [k for k in by_key if k[3:]==(.20,"main")]
    assert len(weak)==59 and len(strong)==39
    assert max(read(k,"error") for k in weak)<.03047
    assert min(read(k,"error") for k in strong)>.165
    assert max(read(k,"drift") for k in by_key)<3.56e-6
    for k in by_key:
        if k[-1]=="main":
            continue
        previous = (*k[:-1],"main" if k[-1]=="time" else "time")
        assert abs(read(k,"B")-read(previous,"B"))<4.21e-6
        assert abs(read(k,"error")-read(previous,"error"))<1.4e-5
    for src in (5,13,17):
        a,b = (src,65,"full",.003,"main"),(src*9,65,"full",.003,"main")
        assert read(a,"rms")>1.8*read(b,"rms")
    print("84   Verified 160 shell counts, 118 runs, weak predictions and five matched copies.")


if __name__=="__main__":
    check()
