"""Study six-line pairings in a pulse experiment. Run python run.py 80."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import combinations, product
from math import pi, sqrt
import os
from pathlib import Path

import numpy as np

import drive
import radial

HERE = Path(__file__).resolve().parent
GRIDS = ((.988,.25,.1,320),(.988,.125,.05,320))
PUSHES = (.0001,.01)
WORDS = ["".join(w) for w in product("mp",repeat=6)]
POSITIONS = {word:i for i,word in enumerate(WORDS)}
LATE = (drive.TIMES>=10000) & (drive.TIMES<16000)
N = 10000


def negate(word):
    return word.translate(str.maketrans("mp","pm"))


def orbit(word):
    return min(word,word[::-1],negate(word),negate(word[::-1]))


def received(word):
    return word[::-1] if word!=word[::-1] else negate(word)


def both(word):
    partner = negate(word[::-1])
    return partner if word!=partner else negate(word)


def manuscript():
    upper = "ppp mmp mpm pmm mmm ppm pmp mpp".split()
    lower = "ppp mmm mmp ppm mpm pmp pmm mpp".split()
    return [lo+hi for hi in upper for lo in [hi]+[k for k in lower if k!=hi]]


def signs(word):
    return tuple(1 if s=="p" else -1 for s in word)


def spectrum(word):
    s = signs(word)
    return tuple(sum(a*b for a,b in zip(s,s[j:])) for j in range(len(s)))


def fixed():
    order = manuscript()
    assert sorted(order)==WORDS
    pairs = {}
    for name,fn in (("received",received),("mawangdui",lambda w:order[order.index(w)^1]),
                    ("complement",negate),("reverse_complement",both)):
        assert all(fn(fn(w))==w and fn(w)!=w for w in WORDS)
        pairs[name] = {(i,POSITIONS[fn(w)]) for i,w in enumerate(WORDS) if w<fn(w)}
    return pairs


def references():
    # The coefficient of each grid's single-push calibration is repeated
    # in every corresponding readout of 69. The two ID blocks start here.
    with (HERE/"readout.csv").open() as f:
        data = {int(r["id"]):complex(float(r["ref_re"]),float(r["ref_im"]))
                for r in csv.DictReader(f) if r["channel"]=="q12"}
    assert list(data)==list(range(2,146))
    assert all(c==data[2 if i<82 else 82] for i,c in data.items())
    return data[2],data[82]


def simulate():
    step = radial.compile_radial()
    radial.controls(step)
    refs = references()
    grids = [drive.prepare(*g) for g in GRIDS]
    interval = round((sqrt(2)-1)*2*pi/grids[0][-1],1)
    jobs = list(product(range(2),range(2),range(64)))
    fits = np.empty((2,2,64),complex)
    sizes = np.empty((2,2,64))

    def one(job):
        index,(g,p,j) = job
        key = (index,*GRIDS[g],6,interval*grids[g][-1]/(2*pi),0,PUSHES[p])
        drive_data = (interval,signs(WORDS[j]),0j)
        return drive.measure(step,key,grids[g],drive_data)

    with (HERE/"diagrams.csv").open("w",newline="") as a, \
         (HERE/"series.csv").open("w",newline="") as b, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        table,records = (csv.writer(f,lineterminator="\n") for f in (a,b))
        table.writerow(("id h dt push word manuscript delay gap sigma q0 qfinal absorbed balance jump "
                        "ref_re ref_im expected_re expected_im re im rms").split())
        records.writerow(["id","time","q12"])
        order = manuscript()
        results = pool.map(one,enumerate(jobs))
        for index,(job,(trial,series)) in enumerate(zip(jobs,results,strict=True)):
            g,p,j = job
            sigma = grids[g][-1]
            scale = refs[g]*(PUSHES[p]/PUSHES[0])
            phase = np.exp(1j*drive.TIMES[LATE]*sigma)
            late = series[LATE,0]
            expected = sum(s*np.exp(1j*sigma*interval*(5-k)) for k,s in enumerate(signs(WORDS[j])))
            z = drive.fit(phase,late)/scale
            size = sqrt(2)*late.std()/abs(scale)
            fits[g,p,j],sizes[g,p,j] = z,size
            table.writerow((index,*GRIDS[g][1:3],PUSHES[p],WORDS[j],order.index(WORDS[j])+1,
                            *trial[9:17],refs[g].real,refs[g].imag,expected.real,expected.imag,
                            z.real,z.imag,size))
            records.writerows((index,t,y) for t,y in zip(drive.TIMES,series[:,0],strict=True))
            a.flush()
            b.flush()
    return fits,sizes


def compare(fits,sizes):
    partners = fixed()
    spectral = np.zeros((64,64),bool)
    scores = np.zeros((64,64,2,2,2),bool)
    with (HERE/"comparisons.csv").open("w",newline="") as f:
        table = csv.writer(f,lineterminator="\n")
        table.writerow(["a","b",*partners,"same_spectrum","h","push","magnitude_gap","complex_gap","rms_gap"])
        keys = [spectrum(w) for w in WORDS]
        for i,j in combinations(range(64),2):
            equal = keys[i]==keys[j]
            spectral[i,j] = spectral[j,i] = equal
            flags = [int((i,j) in pairs) for pairs in partners.values()]
            for g,p in product(range(2),repeat=2):
                x,y = fits[g,p,i],fits[g,p,j]
                amplitude = abs(abs(x)-abs(y))
                rms = abs(sizes[g,p,i]-sizes[g,p,j])
                scores[i,j,g,p] = scores[j,i,g,p] = [amplitude<.05,rms<.05]
                table.writerow((WORDS[i],WORDS[j],*flags,int(equal),GRIDS[g][1],PUSHES[p],
                                amplitude,abs(x-y),rms))
    return spectral,scores


def draws(seed,group):
    """Independent random orders in each group, neighbors paired."""
    rng = np.random.Generator(np.random.PCG64(seed))
    subsets = defaultdict(list)
    for i,w in enumerate(WORDS):
        subsets[group(w)].append(i)
    pieces = []
    for values in subsets.values():
        assert len(values)%2==0
        arr = np.broadcast_to(values,(N,len(values)))
        pieces.append(rng.permuted(arr,axis=1))
    paired = np.concatenate(pieces,axis=1).reshape(N,32,2)
    return paired[:,:,0],paired[:,:,1]


def controls(spectral,scores):
    with (HERE/"controls.csv").open("w",newline="") as f:
        table = csv.writer(f,lineterminator="\n")
        table.writerow("test category count frequency".split())
        for length in (5,6,7):
            words = ["".join(w) for w in product("mp",repeat=length)]
            keys = {w:spectrum(w) for w in words}
            matches = sum(keys[a]==keys[b] for a,b in combinations(words,2))
            rule = sum(keys[a]==keys[received(a)] for a in words if a<received(a))
            table.writerow(("length","all_equal",length,matches))
            table.writerow(("length","rule_equal",length,rule))
        for seed,name,group in ((8001,"random",lambda w:0),
                                (8002,"absolute_sum",lambda w:abs(sum(signs(w)))),
                                (8003,"symmetry",orbit)):
            a,b = draws(seed,group)
            direct = scores[a,b]
            for metric,values in (("spectrum",spectral[a,b].sum(axis=1)),
                                  ("weak_both",direct[:,:,:,0,0].all(axis=2).sum(axis=1)),
                                  ("best",direct.sum(axis=1).max(axis=(1,2,3)))):
                for count,number in enumerate(np.bincount(values,minlength=33)):
                    table.writerow((name,metric,count,number))


if __name__=="__main__":
    controls(*compare(*simulate()))
