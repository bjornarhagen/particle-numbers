"""Decode unseen four-push histories with one weak reference per grid."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import product
from math import pi
import os
from pathlib import Path

import numpy as np

import drive
import radial

HERE = Path(__file__).resolve().parent
WEAK = .0001
GRIDS = {"main":(.988,.25,.1,320), "fine":(.988,.125,.05,320)}
TIMES = drive.TIMES
FIRST = (TIMES>=4000) & (TIMES<10000)
LAST = (TIMES>=10000) & (TIMES<16000)


def cases():
    for grid in GRIDS:
        yield grid,0.,WEAK,(1,)
    for grid in GRIDS:
        for ratio in (1.,.5,.25):
            if grid=="fine" and ratio==.5:
                continue
            for push in ((WEAK,) if ratio==.5 else (WEAK,.03)):
                for signs in product((-1,1),repeat=4):
                    yield grid,ratio,push,signs


def classes(ratio):
    if ratio==.25:
        return [complex(x,y) for x,y in product((-2,0,2),repeat=2)]
    return [complex(x) for x in (-4,-2,0,2,4)]


def nearest(z,labels,absolute=False):
    delta = [abs(abs(z)-abs(k)) if absolute else abs(z-k) for k in labels]
    return [k for d,k in zip(delta,labels) if d<=min(delta)+1e-9]


def decode(series,sigma,reference,ratio,push):
    """The decoder has the schedule and strength, but no access to the signs."""
    phase = np.exp(1j*sigma*TIMES[LAST])
    scale = reference*(push/WEAK)
    z = drive.fit(phase,series[LAST])/scale
    labels = classes(ratio)
    return z,nearest(z,labels),nearest(z,labels,True),nearest(-z,labels)


def pair(z):
    return z.real,z.imag


def assess(series,sigma,reference,ratio,push,ideal,expected):
    z,normal,blind,shifted = decode(series,sigma,reference,ratio,push)
    prediction = (reference*(push/WEAK)*expected*np.exp(1j*sigma*TIMES[LAST])).real
    difference = series[LAST]-prediction
    rms = np.std(difference)*np.sqrt(2)/abs(reference*(push/WEAK))
    return (*pair(reference),*pair(z),abs(z-ideal),abs(z-expected),rms,
            *(pair(normal[0]) if len(normal)==1 else (None,None)),
            int(normal==[ideal]),len(blind),int(ideal in blind),int(shifted==[ideal]))


def main():
    step = radial.compile_radial()
    radial.controls(step)
    prepared = {name:drive.prepare(*params) for name,params in GRIDS.items()}
    period = 2*pi/prepared["main"][-1]
    jobs = []
    for index,(grid,ratio,push,signs) in enumerate(cases()):
        sigma = prepared[grid][-1]
        interval = round(10*period*ratio)/10
        elapsed = np.arange(len(signs)-1,-1,-1)
        predicted = np.sum(np.array(signs)*np.exp(1j*sigma*interval*elapsed))
        phase = {0.:1,1.:1,.5:-1,.25:1j}[ratio]
        ideal = complex(sum(s*phase**int(j) for s,j in zip(signs,elapsed)))
        key = (index,*GRIDS[grid],len(signs),ratio,0,push)
        jobs.append((key,grid,(interval,signs,predicted/len(signs)),ideal,predicted))

    def simulate(job):
        key,grid,schedule,_,_ = job
        return drive.measure(step,key,prepared[grid],schedule)

    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/name).open("w",newline=""))
            w = csv.writer(f,lineterminator="\n")
            w.writerow(header.split())
            return w
        words = table("words.csv","id grid w h dt radius ratio push word total interval gap sigma "
                      "q0 qfinal absorbed balance jump ideal_re ideal_im expected_re expected_im")
        readout = table("readout.csv","id channel ref_re ref_im re im ideal_error expected_error "
                        "wave_error decoded_re decoded_im correct magnitude_count magnitude_hit shifted_hit")
        history = table("history.csv","id time q12 center")
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        references = {}
        for job,(trial,series) in zip(jobs,pool.map(simulate,jobs),strict=True):
            key,grid,(_,signs,_),ideal,predicted = job
            index,w,h,dt,radius,count,ratio,_,push = key
            sigma = prepared[grid][-1]
            word = "".join("p" if s==1 else "m" for s in signs)
            words.writerow((index,grid,w,h,dt,radius,ratio,push,word,sum(signs),
                            *trial[9:17],*pair(ideal),*pair(predicted)))
            history.writerows((index,t,x,y) for t,(x,y) in zip(TIMES,series))
            if count==1:
                references[grid] = drive.fit(np.exp(1j*sigma*TIMES[FIRST]),series[FIRST])
                continue
            for j,name in enumerate(("q12","center")):
                result = assess(series[:,j],sigma,references[grid][j],ratio,push,ideal,predicted)
                readout.writerow((index,name,*result))


if __name__=="__main__":
    main()
