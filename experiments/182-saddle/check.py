"""Audit the delay measurements. Add --replay for independent real-coordinate dynamics."""
from collections import Counter
import csv
from fractions import Fraction
import math
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
FIRST = 1688
ASSIGN = np.arange(2960-96, 2960+97)
CLOCKS = ("separated", "depart2", "depart5", "depart10")
MODELS = ("global", "zero", "line", "frozen", "local", "tangent")


def rows(name):
    path = HERE/(name+".csv")
    if not path.is_file() and name=="sweep165":
        path = HERE.parent/"165-fold"/"sweep.csv"
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def get(x):
    return float(x) if x!="" else None


def close(x, y, tol=1e-8):
    if x is None or y is None:
        return x is y
    return abs(x-y)<=tol


def history(r):
    if not r["W6000"]:
        assert not int(r["resolved"])
        return None
    hits = [tuple(map(int, pair.split("="))) for pair in r["changes"].split()]
    w = np.full(6001-FIRST, int(r["W1688"]))
    prior = FIRST
    for i, v in hits:
        assert prior<i<=6000 and v!=w[i-FIRST]
        w[i-FIRST:] = v
        prior = i
    for i in (1940, 2400, 4000, 6000):
        assert w[i-FIRST]==int(r[f"W{i}"])
    assert r["first"]==(str(hits[0][0]) if hits else "")
    assert r["last"]==(str(hits[-1][0]) if hits else "")
    if int(r["resolved"]):
        assert float(r["min_chord"])>=1e-6 and float(r["peak"])<=8
    return w


def selection(data, branch, details):
    coarse = data[:65]
    net = {Fraction(r["q"]):int(r["positive"])-int(r["negative"])
           for r in rows("sweep165") if r["phase"]=="sweep"}
    assert len(coarse)==65
    misses = Counter()
    bracket = None
    prev = None
    for j, r in enumerate(coarse):
        q = Fraction(j, 64)
        assert (r["role"], int(r["i"]), Fraction(r["q"]), int(r["local_count"]))==("grid", j, q, net[q])
        history(r)
        current = int(r["W6000"]) if int(r["resolved"]) else None
        if current is not None:
            predicted = int(r["W1688"])+net[q]
            middle = int(r["W1940"])
            misses["window_1940"] += predicted!=middle
            misses["window_end"] += predicted!=current
            misses["1940_end"] += middle!=current
            misses["H"] += float(r["H"])>=.75
        misses["unresolved"] += current is None
        misses["switches"] += int(j>0 and current!=prev)
        if (prev, current)==(-2, -1):
            bracket = (q-Fraction(1, 64), q)
        prev = current
    if details:
        print("coarse", Counter(r["W6000"] for r in coarse), dict(misses))
        print("j=62,63,64", [r["W6000"] for r in coarse[-3:]])
    if bracket is None:
        assert not branch
        return None
    a, b = bracket
    for i, r in enumerate(branch):
        history(r)
        q = (a+b)/2
        assert (r["role"], int(r["i"]), Fraction(r["q"]))==("search", i, q)
        if r["resolved"]!="1" or r["W6000"] not in ("-2", "-1"):
            assert i+1==len(branch)
            return None
        if r["W6000"]=="-1":
            b = q
        else:
            a = q
    assert len(branch)==32 and b-a==Fraction(1, 2**38)
    mid = (a+b)/2
    assert len(data)==78
    assert data[65]["role"]=="middle" and Fraction(data[65]["q"])==mid
    for i, row in enumerate(data[66:]):
        p, side = 5+i//2, (-1)**(i+1)
        assert (int(row["i"]), row["role"])==(p, "plus" if side>0 else "minus")
        assert Fraction(row["q"])==mid+Fraction(side, 10**p)
    return mid


def pattern(w, v):
    same = w==v
    off = np.flatnonzero(~same)
    back = sum(a and not b for a,b in zip(same[1:], same))
    i = next((i for i in range(len(w)-1, -1, -1) if same[i]), None)
    final, ok = None, None
    if i is not None and i+1<len(w):
        final = (i+1+FIRST)/40
        ok = int(all(w[i:]==-2) and all(v[i+1:]==-1))
    return (int(off[0]+FIRST) if len(off) else None, back, final, ok)


def mode(k):
    # Diagonalize on an orthonormal basis of the two-dimensional subspace.
    a2 = 1-3*k*k
    c = math.sqrt(6*a2)*k
    value = np.linalg.eigvalsh([[-1.5*a2, c], [c, a2/2-4*k*k]])[1]
    return value, (math.sqrt(.06**2+4*value)-.06)/2


def global_k():
    p = .04
    for _ in range(10):
        p = (3*math.pi+2*math.atan2(math.sqrt(2)*p, math.sqrt(1-3*p*p)))/216
    assert .04<p<.05 and 2*math.sqrt(2)/(1-3*.05**2)**1.5<216
    return -p


def forecasts(clocks, rates):
    k0 = global_k()
    base, neutral = mode(k0)[1], mode(0)[1]
    for col in CLOCKS:
        prior, anchor = clocks[5][col], clocks[6][col]
        for p in range(7, 11):
            times = dict.fromkeys(MODELS)
            if anchor is not None:
                target = (p-6)*math.log(10)
                times["global"] = anchor+target/base
                times["zero"] = anchor+target/neutral
                if prior is not None:
                    times["line"] = anchor+(p-6)*(anchor-prior)
                grid = [anchor]+[i/4 for i in range(601) if i>4*anchor]
                local = [r[0] for r in rates]
                tangent = [math.log(r[1]) if r[1]>0 else None for r in rates]
                def sample(time, values):
                    a, b = math.floor(4*time), math.ceil(4*time)
                    if values[a] is None or values[b] is None:
                        return None
                    return values[a]+(time*4-a)*(values[b]-values[a])
                for method, values in (("local", local), ("tangent", tangent)):
                    prev = init = sample(anchor, values)
                    if init is None:
                        continue
                    if method=="local":
                        times["frozen"] = anchor+target/init
                    total = 0.
                    for start, end in zip(grid, grid[1:]):
                        y = values[round(4*end)]
                        if y is None:
                            break
                        incr = y-prev if method=="tangent" else (y+prev)*(end-start)/2
                        if total+incr>=target:
                            times[method] = end-(total+incr-target)*(end-start)/incr
                            break
                        total, prev = total+incr, y
            for key, estimate in times.items():
                yield (col, p, key), (anchor, clocks[p][col], estimate)


def inspect(data, details):
    rates = []
    for t, r in enumerate(rows("rates")):
        assert float(r["t"])==t/4 and close(float(r["global_k"]), global_k())
        assert close(float(r["global_rate"]), mode(global_k())[1])
        k = get(r["local_k"])
        if k is None:
            assert r["center"]==r["phi"]==r["rate"]==""
            value = None
        else:
            assert k<0<1-3*k*k and abs(float(r["center"]))<4
            value = mode(k)[1]
            assert close(float(r["rate"]), value)
        rates.append((value, float(r["tangent"])))
    measured = {}
    for j, r in enumerate(rows("controls")):
        p = j+5
        assert int(r["power"])==p
        a,b = map(history, data[66+2*j:68+2*j])
        if a is not None and b is not None:
            for key, z in zip(("first", "returns", "separated", "pattern"), pattern(a,b)):
                assert close(get(r[key]), z)
        measured[p] = {key:get(r[key]) for key in CLOCKS}
        if details:
            print(p, *(r[k] for k in ("first", "returns", "separated", "pattern", "depart5")))
    assert len(measured)==6
    if not rates:
        assert not rows("forecasts")
        return {}
    assert len(rates)==601
    scores = dict(forecasts(measured, rates))
    assert len(rows("forecasts"))==len(scores)
    keys = set()
    for r in rows("forecasts"):
        key = r["measure"], int(r["power"]), r["model"]
        assert key not in keys
        keys.add(key)
        start, actual, estimate = scores[key]
        error = None if estimate is None or actual is None else estimate-actual
        for col, value in zip(("anchor","observed","estimate","error"), (start,actual,estimate,error)):
            assert close(get(r[col]), value)
    if details:
        for col in CLOCKS:
            for method in MODELS:
                error = [abs(a-b) for (c,p,m), (_,a,b) in scores.items()
                         if p<10 and c==col and m==method and a is not None and b is not None]
                if error:
                    print(col, method, len(error), np.mean(error), max(error))
    return scores


def solve(label):
    q = Fraction(label["q"])
    focus = label["role"]=="middle"
    n = 3456
    x = np.arange(n)
    dist = np.minimum(x%128+.5, 127.5-x%128)/64
    pulse = 10*dist**3-15*dist**4+6*dist**5
    standard = pulse*np.isin(x//128, (0,1,9,16,17,19))
    mult = 11/(5*standard.std())
    gain = mult*(standard-standard.mean())
    gain[128:256] += mult*float(q-1)*pulse[128:256]
    a = np.ones(n)
    b = np.zeros(n)
    prior_a, prior_b = a, -gain*(4003/160000)
    r = np.zeros(n)
    s = np.zeros(n)
    old_r, old_s = r.copy(), s.copy()
    old_s[128:256] = -mult*(4003/160000)*pulse[128:256]
    curve, fields, tangent = [], [], []
    peak = 1.
    def step(y, z, f):
        # Use separate acceleration and leapfrog layers.
        lap = 256*(np.roll(y, 1)+np.roll(y, -1)-2*y)
        return y+((3997/4000)*(y-z)+(lap+f)/1600)*(4000/4003)
    for tick in range(6001):
        power = a*a+b*b
        top = power.max()
        if not np.isfinite(top) or top>64:
            return None
        peak = max(peak, top)
        if tick>=FIRST:
            ax, by = np.roll(a, -1), np.roll(b, -1)
            side = a*by-b*ax
            count = np.count_nonzero((b<=0)&(by>0)&(side>0))
            count -= np.count_nonzero((b>0)&(by<=0)&(side<0))
            curve.append(count)
        if tick%10==0 and label["role"] in ("middle", "minus", "plus"):
            fields.append(a[ASSIGN]+1j*b[ASSIGN])
            if focus:
                tangent.append(r[ASSIGN]+1j*s[ASSIGN])
        if tick==6000:
            break
        f = 1-power
        if focus:
            alpha = 2*(a*r+b*s)
            old_r, r = r, step(r, old_r, f*r-alpha*a)
            old_s, s = s, step(s, old_s, f*s-alpha*b)
        prior_a, a = a, step(a, prior_a, f*a)
        prior_b, b = b, step(b, prior_b, f*b)
    u, old = a+1j*b, prior_a+1j*prior_b
    def gradient(v):
        return 16*np.diff(v, append=v[0])
    midpoint, difference = (u+old)/2, u-old
    energy = ((800-.25)*abs(difference)**2-abs(gradient(difference))**2/8
              +abs(gradient(midpoint))**2/2+abs(1-old.conj()*u)**2/4).sum()/16
    delta = np.diff(u, append=u[0])
    weights = np.zeros(n)
    np.divide(-np.real(u.conj()*delta), abs(delta)**2, where=abs(delta)>0, out=weights)
    chord = min(abs(u+delta*weights.clip(0,1)))
    return np.array(curve), energy, chord, np.array(fields), np.array(tangent), math.sqrt(peak)


def crossing(u, v, threshold):
    series = np.linalg.norm(u-v, axis=1)/(2*math.sqrt(193))
    idx = np.flatnonzero(series>=threshold)
    if len(idx):
        t = idx[0]
        return (t-(series[t]-threshold)/(series[t]-series[t-1]))/4


def profiles(field, tangent, anchor, flags):
    records = {float(r["t"]):r for r in rows("profiles")}
    times = []
    kg = global_k()
    def cosine(a, b):
        return abs((a*b.conj()).real.sum())/np.linalg.norm(a)/np.linalg.norm(b)
    for i, (u, v) in enumerate(zip(field, tangent, strict=True)):
        t = i/4
        rms = np.linalg.norm(v)/math.sqrt(193)
        j = np.argmin(abs(u[32:161]))+32
        k = None
        if 32<j<160:
            a, b, c = abs(u[j-1:j+2])**2
            first, second = (c-a)/2, (a+c)/2-b
            if second>0 and 0<b-first*first/(4*second)<2/3:
                k = -math.sqrt((b-first*first/(4*second))/2)
        times.append((mode(k)[1] if k is not None else None, rms))
        if anchor is None or abs(t-anchor)>8:
            continue
        if t not in records:
            flags["profile_window"] += 1
            continue
        row = records.pop(t)
        if k is None or not rms:
            if row["delta_p"]:
                flags["profile"] += 1
            continue
        x = j-first/(2*second)
        y = np.interp(x, np.arange(193), u)
        z = (np.arange(193)-x)/16
        def shape(w):
            root = math.sqrt(1-3*w*w)
            phase = -1j*y/abs(y)*(np.cos(w*z)+1j*np.sin(w*z))
            f = np.tanh(root*z/math.sqrt(2))
            dip = phase*(root*f-1j*math.sqrt(2)*w)
            factor = 3*math.sqrt(2)*w*root/(1.5*root*root+mode(w)[0])
            direction = phase*(factor*f+1j)/np.cosh(root*z/math.sqrt(2))
            return np.linalg.norm(dip-u)/np.linalg.norm(u), cosine(direction, v), cosine(1j*dip,v)
        a,b,_ = shape(kg)
        c,d,phase = shape(k)
        vals = abs(kg-k), a, c, b, d, shape(0)[1], phase
        if not all(close(get(x), y, .005) for x,y in zip(list(row.values())[1:], vals, strict=True)):
            flags["profile"] += 1
    if records:
        flags["profile_window"] += len(records)
    return times


def replay(data, branch, scores):
    flags = Counter()
    pairs = {}
    base = None
    for row in data+branch:
        name, i = row["role"], int(row["i"])
        group = "stress" if i==10 and name in ("minus", "plus") else name
        result = solve(row)
        if result is None or not row["W6000"]:
            flags[group+"_unresolved"] += 1
            continue
        w, energy, radius, field, tangent, peak = result
        if any(history(row)!=w):
            flags[group+"_history"] += 1
        if int(row["W6000"])!=w[-1]:
            flags[group+"_terminal"] += 1
        if abs(float(row["H"])-energy)>.001:
            flags[group+"_energy"] += 1
        if int(row["resolved"])!=int(radius>=1e-6):
            flags[group+"_resolution"] += 1
        if name in ("minus", "plus"):
            pairs[i,name] = w,field
        elif name=="middle":
            base = field,tangent
    if scores and base is not None and len(pairs)==12:
        measured = {}
        for i, row in enumerate(rows("controls"), 5):
            a,u = pairs[i,"minus"]
            b,v = pairs[i,"plus"]
            a1,a2,t,p = pattern(a, b)
            obs = [t]+[crossing(u, v, r) for r in (.002,.005,.01)]
            measured[i] = dict(zip(CLOCKS, obs))
            for key,value in zip(("first","returns","pattern",*CLOCKS), (a1,a2,p,*obs)):
                if not close(value, get(row[key]), .1 if key in CLOCKS else .001):
                    flags[("stress_" if i==10 else "clock_")+key] += 1
        rate = profiles(*base, measured[6]["depart5"], flags)
        for key, values in forecasts(measured, rate):
            if not all(close(a,b,.1) for a,b in zip(values, scores[key])):
                flags[("stress_" if key[1]==10 else "forecast_")+key[2]] += 1
    print("182 real replay differences", dict(flags))


def verify(full, details):
    branch, data = rows("search"), rows("sweep")
    mid = selection(data, branch, details)
    if mid is None:
        assert not rows("controls") and not rows("forecasts")
        scores = {}
    else:
        scores = inspect(data, details)
    if full:
        replay(data, branch, scores)
    print("182 checked", len(data), "samples and", len(branch), "search probes")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--replay" in sys.argv, "--details" in sys.argv)
