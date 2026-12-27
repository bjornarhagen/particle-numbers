"""Measure both chord minima on the same full launches. Run with python run.py 95."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os
from pathlib import Path

import numpy as np

import chords
import homometry as study


HERE = Path(__file__).resolve().parent
EDGES = "id family ax ay bx by old stable"
REPLAYS = (study.TRIALS+" old_min old_tick old_j old_ax old_ay old_bx old_by "
           "new_min new_tick new_j new_ax new_ay new_bx new_by old_low_only new_low_only "
           "exact match changes phase")


def adversaries():
    """Double-precision inputs only. Keep both orientations of every test."""
    yield "example",complex(.9878865354729939,.15517793989857323),complex(.9878865354729938,.15517793989857326)
    yield "zero",0j,0j
    yield "zero",0j,3-4j
    yield "equal",1+1j,1+1j
    yield "opposite",1+1j,-1-1j
    yield "opposite",1+2j,-3-6j
    for threshold in (1e-8,.7):
        for y in (np.nextafter(threshold,0.),threshold,np.nextafter(threshold,1.)):
            yield "threshold",complex(-1,y),complex(1,y)
            yield "threshold",complex(-.5,y),complex(2,y)
            yield "threshold",complex(y,0),complex(1,0)
    rng = np.random.Generator(np.random.PCG64(9501))
    for _ in range(1024):
        u = np.exp(2j*np.pi*rng.random())
        x = np.array((u.real,u.imag))
        shift = rng.integers(-8,9,size=2)
        direction = np.where(shift<0,-np.inf,np.inf)
        for step in range(8):
            x = np.where(abs(shift)>step,np.nextafter(x,direction),x)
        z = complex(*x)
        yield "neighbors",u,z
        scale = 2.**int(rng.integers(-40,41))
        yield "opposite",scale*u,-scale*z
        yield "random",scale*u,scale*complex(*rng.normal(size=2))


def synthetic(lib):
    rows = [(tag,*xy) for tag,a,b in adversaries() for xy in ((a,b),(b,a))]
    inputs = np.array([(a,b) for _,a,b in rows],dtype=complex)
    values = np.empty((len(rows),2))
    lib.distances(len(rows),inputs.ctypes.data,values.ctypes.data)
    with (HERE/"edges.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(EDGES.split())
        for i,((tag,a,b),result) in enumerate(zip(rows,values,strict=True)):
            writer.writerow((i,tag,a.real,a.imag,b.real,b.imag,*result))


def read(name):
    with (HERE/(name+"89.csv")).open() as stream:
        yield from csv.DictReader(stream)


def jobs():
    cases = list(study.settings())
    phases = iter(read("snapshot"))
    for row,log in zip(read("trials"),read("changes"),strict=True):
        if row["mark"]=="subset":
            continue
        snap = next(phases)
        assert row["id"]==log["id"]==snap["id"]
        case = cases[int(row["group"])]
        mark = row["mark"]
        points = study.MASKS[case.n]["AB".index(mark)]
        key = (int(row["id"]),case,row["mesh"],mark,points)
        yield key,row,log["values"],snap["phase"]
    assert next(phases,None) is None


def replay(lib,job):
    key,reference,log,phases = job
    capture = np.empty(16)
    def kernel(*args):
        return lib.audit_ring(*args,capture.ctypes.data)
    row,packed,phase,_ = study.simulate(kernel,key)
    assert len(phase.split())==8*key[1].n
    evidence = []
    for z in (capture[:7],capture[7:14]):
        evidence.extend((np.sqrt(z[0]),int(z[1]),int(z[2]),*z[3:]))
    evidence.extend(map(int,capture[14:]))
    assert evidence[7]==row[study.TRIALS.split().index("late_edge")]
    exact = match = log==packed and phases==phase
    for name,value in zip(study.TRIALS.split(),row,strict=True):
        if name=="late_edge":
            value = evidence[0]
        if isinstance(value,str):
            ok = close = value==reference[name]
        else:
            old = float(reference[name])
            ok = value==old
            close = ok or (isinstance(value,(float,np.floating)) and
                           abs(value-old)<=max(1e-10,1e-11*max(abs(value),abs(old))))
        exact &= ok
        match &= close
    return (*row,*evidence,int(exact),int(match),packed,phase)


def main():
    lib = chords.compile_ring(audit=True)
    synthetic(lib)
    workers = max(1,min(2,int(os.environ.get("WORKERS","2"))))
    with ThreadPoolExecutor(max_workers=workers) as pool, (HERE/"replays.csv").open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(REPLAYS.split())
        for i,row in enumerate(pool.map(lambda job:replay(lib,job),jobs()),1):
            assert len(row)==len(REPLAYS.split())
            writer.writerow(row)
            if i%120==0:
                print("Recorded",i,"of 3840 full replays",flush=True)
        assert i==3840


if __name__=="__main__":
    main()
