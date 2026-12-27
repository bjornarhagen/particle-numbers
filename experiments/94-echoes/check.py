"""Check local pulse echoes without importing the evolution driver."""
import csv
from itertools import product
from math import ceil, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MULTIPLE = (25,65,85,125,145)
SINGLE = (5,13,45,137)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(actual,expected,tol=1e-10):
    np.testing.assert_allclose(actual,expected,atol=tol,rtol=tol)


def directions():
    previous = read(HERE.parent/"84-shells"/"lattice.csv")
    records = read(HERE/"orbits.csv")
    assert len(records)==len(previous)==160
    groups = {}
    for n,(r,s) in enumerate(zip(records,previous,strict=True),1):
        assert n==int(r["N"])==int(s["shell"]) and r["prime"]==s["prime"]
        vectors = [(a,b) for a,b in product(range(-12,13),repeat=2) if a*a+b*b==n]
        assert len(vectors)==int(r["directions"])==int(s["square"])
        reps = {(max(abs(a),abs(b)),min(abs(a),abs(b))) for a,b in vectors}
        groups[n] = sorted(reps,reverse=True)
        assert len(reps)==int(r["groups"])
        for j in (1,2):
            coords = r[f"a{j}"],r[f"b{j}"]
            if j<=len(reps):
                assert tuple(map(int,coords))==groups[n][j-1]
            else:
                assert coords==("","")
    assert {n for n,x in groups.items() if len(x)==2}==set(MULTIPLE)|{50,100,130}
    return groups


def expected():
    cases = set()
    for n in SINGLE+MULTIPLE:
        for shape in (["square"] if n in MULTIPLE else ["square","rectangle","repeat"]):
            for g,A in product(["main","fine","time"],[.001,.2]):
                if g=="time" and not (n==65 or (n==137 and shape!="square")):
                    continue
                cases.add((n,shape,g,A))
    return cases


def spectrum(n,C,copies):
    # Fourier integral by oversampled periodic quadrature in physical space.
    size = 2*ceil(24*sqrt(n))
    horizontal = np.arange(size*C)
    vertical = np.arange(size)
    period = size*C//copies
    x = (horizontal+period//2)%period-period//2
    y = (vertical+size//2)%size-size//2
    step = 2*pi*sqrt(n)/size
    r2 = (x[:,None]**2+y**2)*step**2
    pulse = np.clip(1-r2/25,0,1)**14
    close(np.mean(pulse),25*pi*copies/(15*4*pi*pi*n*C))
    close(np.mean(pulse**2),25*pi*copies/(29*4*pi*pi*n*C))
    coeff = np.fft.rfft2(pulse)/pulse.size
    assert np.max(abs(coeff.imag))<1e-12
    a = (horizontal+size*C//2)%(size*C)-size*C//2
    b = np.arange(size//2+1)
    keep = np.nonzero(a[:,None]**2+C*C*b*b<=256*C*C*n)
    i,j = a[keep[0]],b[keep[1]]
    return i,j,coeff[keep].real*np.where(j==0,1,2)


def independently_predict(n,C,mode,t,spec):
    i,j,G = spec
    a,b = mode
    # Integrate both frequency shifts separately. Each oscillator's Green
    # function reduces to a product of two sinc functions for a cosine drive.
    omega = sqrt(3)
    nu = np.sqrt(2+((i/C)**2+j*j)/n)
    weight = -3*G/(sqrt(2)*omega*nu)
    response = np.zeros_like(t)
    for sign in (-1,1):
        mu = np.sqrt(2+((i/C+sign*a)**2+(j+sign*b)**2)/n)
        for k,time in enumerate(t):
            def driven(v):
                return np.sinc((mu-v)*(time/(2*pi)))*np.sinc((mu+v)*(time/(2*pi)))
            response[k] += .5*time*time*np.sum(weight*(driven(omega-nu)-driven(omega+nu)))
    return response


def reference(key,r,table,groups):
    n,shape,grid,A = key
    C,copies = 1+int(shape!="square"),1+int(shape=="repeat")
    first = groups[n][0]
    second = groups[n][1] if n in MULTIPLE else first[::-1]
    assert (int(r["width"]),int(r["copies"]))==(C,copies)
    assert tuple(int(r[k]) for k in ("a1","b1","a2","b2"))==first+second
    L = 2*pi*sqrt(n)
    close(float(r["L"]),L)
    cut = 10 if grid=="fine" else 8
    assert int(r["cut"])==cut and float(r["dt"])==(1/16 if grid=="main" else 1/32)
    assert int(r["nx"])==C*int(r["ny"]) and int(r["ny"])>4*sqrt(n)*cut
    t = table[:,1]
    assert np.array_equal(t,np.arange(ceil(6*L)+1)/4)
    assert (table[0,2:8]==0).all()
    energy = table[:,8:11]
    assert np.min(energy)>0
    close(energy[0,1]/energy[0,2],1)
    V = 4*pi*pi*n*C
    close(energy[0,0]/(.5*A*A),copies*25*pi/(29*V),1e-11)
    for j in range(3):
        close(float(r[f"drift{j}"]),max(abs(energy[:,j]/energy[0,j]-1)))
    return first,second


def verify_template(key,z,first,second):
    n,shape,grid,A = key
    C = 1 if shape=="square" else 2
    copies = 2 if shape=="repeat" else 1
    spec = spectrum(n,C,copies)
    L = 2*pi*sqrt(n)
    times = [1,round((L-5)*4)-1,round(L*4),round(L*5),len(z)-2]
    for j,mode in enumerate([first,second]):
        i,k,coef = spec
        a,b = mode
        scale = 1 if b==0 else 2
        cross = float(coef[(i==C*a)&(k==b)].item())/scale
        close(z[0,9+j]/A**2,.5+z[0,8]/A**2+sqrt(2)*cross,1e-11)
        expected = independently_predict(n,C,mode,z[times,1],spec)
        close(z[times,11+j],expected,1e-10)


def evaluate(key,r,z):
    n,shape,grid,A = key
    t,h1,h2,pulse,stripe,off1,off2,e0,e1,e2,s1,s2 = z[:,1:].T
    L = 2*pi*sqrt(n)
    early = t<L-5
    late = (t>=L)&(t<=1.5*L)
    contrast = (h1-h2)/A**2
    model = s1-s2
    rms = lambda x:np.linalg.norm(x)/sqrt(len(x))
    close([float(r[k]) for k in ("model_early","early","max_early","model_late","late")],
          [rms(model[early]),rms(contrast[early]),max(abs(contrast[early])),
           rms(model[late]),rms(contrast[late])])
    if rms(model[late])>=1e-5:
        close(float(r["error"]),rms((model-contrast)[late])/rms(model[late]),1e-8)
    else:
        assert not r["error"]
    outcomes = []
    for scope in ("before","score"):
        mask = early if scope=="before" else late
        separation = rms(model[mask])
        for j,raw in enumerate([h1,h2],1):
            name = f"{scope}{j}"
            value = None
            if separation>=1e-5:
                unknown = (raw[mask]-pulse[mask]-stripe[mask])/A**2
                d1 = rms(unknown-s1[mask])
                d2 = rms(unknown-s2[mask])
                value = (d2**2-d1**2)/separation**2
                close(float(r[name]),value,1e-7)
                if scope=="score":
                    margin = min(abs(value+.5),abs(value-.5))*separation*A**2/2
                    close(float(r[f"margin{j}"]),margin,1e-12)
            else:
                assert not r[name]
                if scope=="score":
                    assert not r[f"margin{j}"]
            outcomes.append(0 if value is None or abs(value)<=.5 else 1 if value>0 else 2)
    moved = None
    if n in SINGLE and shape=="square" and A==.001:
        ka,kb = (float(r[a])/sqrt(n) for a in ("a1","a2"))
        linear = A*sqrt(2/3)*(np.cos(ka)-np.cos(kb))*np.sin(sqrt(3)/4)
        moved = abs((off1[1]-off2[1])/linear-1)
    return outcomes,contrast[late],moved


def load():
    groups = directions()
    jobs = expected()
    rows = read(HERE/"trials.csv")
    assert len(jobs)==len(rows)==74
    traces = np.loadtxt(HERE/"traces.csv",delimiter=",",skiprows=1)
    assert traces.shape[1]==13 and np.isfinite(traces).all()
    splits = np.flatnonzero(np.diff(traces[:,0]))+1
    results = {}
    for j,(r,z) in enumerate(zip(rows,np.split(traces,splits),strict=True)):
        key = int(r["N"]),r["shape"],r["grid"],float(r["A"])
        n,shape,grid,A = key
        jobs.remove(key)
        assert int(r["id"])==j and (z[:,0]==j).all()
        first,second = reference(key,r,z,groups)
        if grid=="main" and A==.001:
            verify_template(key,z,first,second)
        else:
            assert np.array_equal(z[:,11:],results[n,shape,"main",.001][1][:,11:])
        results[key] = (r,z,*evaluate(key,r,z))
    assert not jobs
    return results


def resolution(results):
    flags = {}
    for key,(r,z,labels,signal,moved) in results.items():
        n,shape,g,A = key
        if g=="fine":
            continue
        _,_,other,fine,_ = results[n,shape,"fine",A]
        diff = np.linalg.norm(signal-fine)/max(np.linalg.norm(fine),1e-5*sqrt(len(fine)))
        flags[key] = diff,labels[2:]!=other[2:]
    return flags


def check():
    results = load()
    changes = resolution(results)
    decoded = []
    for n,shape in [(n,"square") for n in MULTIPLE]+[(n,"rectangle") for n in SINGLE]:
        correct = all(results[n,shape,g,.001][2][2:]==[1,2] for g in ("main","fine"))
        decoded.append(correct)
    print(f"94   Verified {len(results)} paired pulse tests. "
          f"{sum(decoded)}/9 weak pairs decoded on both grids.")


if __name__=="__main__":
    check()
