"""Blindly reconstruct late readings, then compare with ideal codes and pulse histories."""
from collections import defaultdict
import csv
from itertools import combinations, groupby, product
import math
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent


def table(name):
    with (HERE/(name+".csv")).open() as f:
        for row in csv.DictReader(f):
            yield {k:v if k in ("word","channel","grid") else float(v) if v else None
                   for k,v in row.items()}


def close(a,b):
    assert abs(a-b)<1e-8,(a,b)


def schedules():
    rows=list(table("words"))
    assert [r["id"] for r in rows]==list(range(146))
    wanted={(grid,0.,.0001,"p") for grid in ("main","fine")}
    for grid,ratio,push in product(("main","fine"),(1.,.5,.25),(.0001,.03)):
        if ratio==.5 and (grid=="fine" or push==.03):
            continue
        wanted.update((grid,ratio,push,"".join(word)) for word in product("mp",repeat=4))
    for r in rows:
        grid=r["grid"]
        ratio=r["ratio"]
        wanted.remove((grid,ratio,r["push"],r["word"]))
        h=.25 if grid=="main" else .125
        assert (r["h"],r["dt"],r["radius"],r["w"])==(h,.4*h,320,.988)
        assert 0<r["sigma"]<r["gap"] and r["sigma"]==rows[int(grid=="fine")]["sigma"]
        assert r["interval"]==round(ratio*math.tau/rows[0]["sigma"],1)
        close(r["interval"]/r["dt"],round(r["interval"]/r["dt"]))
        assert abs(r["qfinal"]+r["absorbed"]-r["q0"])<=r["balance"]+1e-12
        assert 0<=r["balance"]<1e-7*r["q0"] and 0<=r["jump"]<1e-7*r["q0"]
    assert not wanted
    return rows


def coefficient(y,t,sigma):
    """Eliminate the intercept, then solve the 2×2 normal equations."""
    x=np.cos(sigma*t)
    z=np.sin(sigma*t)
    x-=x.mean()
    z-=z.mean()
    v=y-y.mean()
    xx,xz,zz,xy,zy=x@x,x@z,z@z,x@v,z@v
    return complex(zz*xy-xz*zy,xz*xy-xx*zy)/(xx*zz-xz*xz)


def ideal(word,ratio):
    if len(word)==1:
        return 1
    a,b,c,d=(1 if k=="p" else -1 for k in word)
    return {1.:a+b+c+d,.5:d-c+b-a,.25:complex(d-b,c-a)}[ratio]


def audit(rows):
    reference={}
    groups=defaultdict(dict)
    saved={(r["id"],r["channel"]):r for r in table("readout")}
    assert len(saved)==288
    with (HERE/"history.csv").open() as f:
        reader=csv.reader(f)
        assert next(reader)==["id","time","q12","center"]
        for r,(index,seq) in zip(rows,groupby(reader,lambda a:int(a[0])),strict=True):
            assert r["id"]==index
            history=np.array(list(seq),dtype=float)
            assert np.isfinite(history).all() and np.array_equal(history[:,1],np.arange(0,16001,10))
            grid,ratio,push,sigma=r["grid"],r["ratio"],r["push"],r["sigma"]
            labels=set(ideal(w,ratio) for w in product("mp",repeat=4)) if ratio else set()
            for j,name in enumerate(("q12","center"),2):
                if not ratio:
                    reference[grid,name]=coefficient(history[400:1000,j],history[400:1000,1],sigma)
                    continue
                # No word-dependent quantity enters the following six lines.
                t,y=history[1000:1600,1],history[1000:1600,j]
                scale=reference[grid,name]*push/.0001
                z=coefficient(y,t,sigma)/scale
                label=min(labels,key=lambda target:abs(z-target))
                by_size=min(abs(abs(z)-abs(a)) for a in labels)
                tied=[a for a in labels if abs(abs(z)-abs(a))<=by_size+1e-9]
                assert sum(abs(z-a)<=abs(z-label)+1e-9 for a in labels)==1
                word=r["word"]
                target=ideal(word,ratio)
                assert r["total"]==word.count("p")-word.count("m")
                assert complex(r["ideal_re"],r["ideal_im"])==target
                prediction=0j
                phi=sigma*r["interval"]
                for letter in word:
                    prediction=prediction*complex(math.cos(phi),math.sin(phi))+(1 if letter=="p" else -1)
                close(prediction,complex(r["expected_re"],r["expected_im"]))
                record=saved.pop((index,name))
                close(reference[grid,name],complex(record["ref_re"],record["ref_im"]))
                close(z,complex(record["re"],record["im"]))
                assert label==complex(record["decoded_re"],record["decoded_im"])
                assert record["correct"]==(target==label)
                assert record["shifted_hit"]==(target==-label)
                assert record["magnitude_count"]==len(tied)
                assert record["magnitude_hit"]==(target in tied)
                close(abs(z-prediction),record["expected_error"])
                close(abs(z-target),record["ideal_error"])
                c=scale*prediction
                diff=y-(c.real*np.cos(sigma*t)-c.imag*np.sin(sigma*t))
                error=np.linalg.norm(diff-diff.mean())*math.sqrt(2/len(t))/abs(scale)
                close(error,record["wave_error"])
                # Exploratory checks on the raw time signal, independent of the fit.
                dev=y-y.mean()
                idx=np.flatnonzero((dev[:-1]<=0)&(dev[1:]>0))
                up=t[idx]-10*dev[idx]/(dev[idx+1]-dev[idx])
                period=np.diff(up).mean() if len(up)>1 else None
                groups[grid,ratio,push,name][word]=dict(
                    target=target,z=z,residual=z-prediction,error=error,correct=(target==label),
                    ties=len(tied),hit=target in tied,period=period,size=math.sqrt(2)*y.std()/abs(scale))
    assert not saved
    return groups


def spreads(group):
    return {(a,b):abs(group[a]["residual"]-group[b]["residual"])
            for a,b in combinations(sorted(group),2) if group[a]["target"]==group[b]["target"]}


def check():
    groups=audit(schedules())
    assert len(groups)==18 and all(len(group)==16 for group in groups.values())
    total=correct=unique=strong=strong_correct=0
    for (grid,ratio,push,channel),group in groups.items():
        if channel!="q12":
            continue
        if push==.0001:
            total+=len(group)
            correct+=sum(r["correct"] and abs(r["z"]-r["target"])<.20 for r in group.values())
            unique+=sum(r["ties"]==1 and r["hit"] for r in group.values())
            assert all(r["hit"] for r in group.values())
            assert max(spreads(group).values())<.25
        else:
            strong+=len(group)
            strong_correct+=sum(r["correct"] and abs(r["z"]-r["target"])<.20 for r in group.values())
    assert (total,correct,unique)==(80,80,26)
    assert (strong_correct,strong)==(12,64)
    for grid in ("main","fine"):
        weak=groups[grid,1.,.0001,"q12"]
        large=groups[grid,1.,.03,"q12"]
        assert 785<weak["pppp"]["period"]<788
        assert 900<large["pppp"]["period"]<920
        assert large["pppp"]["size"]>3.9 and abs(large["pppp"]["z"])<.25
        assert spreads(large)["mmmp","pmmm"]>3
        assert 27<large["mmpp"]["size"]/large["mppm"]["size"]<30
        assert 28<large["mmpp"]["error"]/large["mppm"]["error"]<30
    for ratio in (1.,.25):
        a,b=[spreads(groups[g,ratio,.03,"q12"]) for g in ("main","fine")]
        assert a.keys()==b.keys()
        assert sum(min(a[k],b[k])>.25 for k in a)==(19 if ratio==1 else 8)
    for channel in ("center","q12"):
        for push,n,hits in ((.0001,80,80),(.03,24,12)):
            entries=[r for k,g in groups.items() if k[2:]==(push,channel) for r in g.values()]
            assert sum(r["correct"] for r in entries)==n
            assert sum(abs(r["z"]-r["target"])<.2 for r in entries)==hits
    print(f"69   Verified {total+strong} four-pulse signals against independent references."
          f" Met the charge readout target in {correct}/{total} weak and {strong_correct}/{strong} strong cases.")


if __name__=="__main__":
    check()
