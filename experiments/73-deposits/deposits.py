"""Measure the radiation beyond two stations at independent instants."""
from concurrent.futures import ThreadPoolExecutor
import csv
import ctypes as C
import os
from pathlib import Path
import subprocess

import numpy as np

import escape

HERE = Path(__file__).resolve().parent
WIDTH, DURATION, RATE = 224, 180, 8
TIMES = np.arange(DURATION*RATE+1)/RATE
STATIONS = ((14, 2, 20, 10), (18, 5, 25, 11))


def launches():
    with (HERE/"results.csv").open() as f:
        windows = {(int(r["target"]), float(r["fraction"])):float(r["speed"])
                   for r in csv.DictReader(f)
                   if float(r["h"])==1/32 and float(r["half_gap"])==8}
    for h in (1/32,1/48):
        for v in (.265,.267,.1988,.22645,.1884,.18841):
            if h==1/32 or v in (.265,.1988,.1884):
                yield "broad", h, 8, v
        for n in range(4,8):
            yield "middle", h, 8, windows[n,0]
            if h==1/32:
                yield "offset", h, 8, windows[n,.4]
        if h==1/32:
            for v in (.213,.240):
                yield "stress", h, 8, v
            for v in (.265,windows[4,0],windows[7,0]):
                yield "shift", h, 10, v
        yield "rest", h, 8, 0.
        yield "packet", h, 0, 0.


def compile_solver():
    path = HERE/"deposit.so"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off",
                    "-shared","-fPIC",str(HERE/"deposit.cpp"),"-o",str(path)],check=True)
    solver = C.CDLL(str(path)).record
    i,d,p = C.c_int,C.c_double,C.c_void_p
    solver.argtypes = [i,i,i,d,d,d,d,i,p,p,p,p]
    solver.restype = i
    return solver


def run(solver,key):
    case,h,gap,speed = key
    dt = h/5
    stride = round(1/(RATE*dt))
    assert abs(stride*dt-1/RATE) < 1e-14
    measurements = np.empty((len(TIMES),8))
    events = np.empty((len(TIMES)-1)*stride)
    count = solver(round(WIDTH/h),len(TIMES),stride,h,dt,gap,speed,case=="packet",
                   escape.STAGES.ctypes.data,escape.STENCIL.ctypes.data,
                   measurements.ctypes.data,events.ctypes.data)
    assert np.isfinite(measurements).all() and np.isfinite(events[:count]).all()
    print("Measured",case,h,gap,speed,count,flush=True)
    return measurements,events[:count].copy()


def slot(time):
    return int(np.searchsorted(TIMES,time))


def score(index,events,data,unit):
    for radius,col,delay,wait in STATIONS:
        blocked = np.flatnonzero(data[:,col+2]>-.6)
        end = int(blocked[0]) if len(blocked) else len(data)
        for j,time in enumerate(events):
            a,b = slot(time+delay),slot(time+delay+2)
            if b>=len(data):
                status = "short"
            elif b>=end:
                status = "wall"
            elif j+1<len(events) and events[j+1]-time<wait:
                status = "crowded"
            else:
                status = "scored"
            values = [data[k,col]/unit if k<len(data) else None for k in (a,b)]
            yield index,radius,j+1,time,status,*values


def main():
    solver = compile_solver()
    keys = list(launches())
    assert len(keys)==30 and keys[0]==("broad",1/32,8,.265)
    with (HERE/"launches.csv").open("w",newline="") as a, \
         (HERE/"signals.csv").open("w",newline="") as b, \
         (HERE/"meetings.csv").open("w",newline="") as c, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        launch,signal,meeting = (csv.writer(f,lineterminator="\n") for f in (a,b,c))
        launch.writerow("id case h dt gap speed width duration count energy drift unit".split())
        signal.writerow("id time center energy e14 flux14 max14 e18 flux18 max18".split())
        meeting.writerow("id radius number time status first second".split())
        for index,(key,(data,events)) in enumerate(zip(keys,pool.map(lambda k:run(solver,k),keys),strict=True)):
            case,h,gap,speed = key
            if index==0:
                assert len(events)==1
                unit = data[slot(events[0]+20),2]
                assert unit>0
            change = np.max(abs(data[:,1]/data[0,1]-1))
            launch.writerow((index,case,h,h/5,gap,speed,WIDTH,DURATION,len(events),data[0,1],change,unit))
            signal.writerows((index,t,*row) for t,row in zip(TIMES,data,strict=True))
            meeting.writerows(score(index,events,data,unit))
            for f in (a,b,c):
                f.flush()


if __name__=="__main__":
    main()
