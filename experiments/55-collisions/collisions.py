"""One planar vortex pair at a time. Write all sampled times, including ambiguous ones."""
import csv
import ctypes as ct
from contextlib import ExitStack
import math
import os
from pathlib import Path
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
DR = 1 / 128
CAP = 256


def compile_solver():
    lib = HERE / "collide.so"
    subprocess.run([os.environ.get("CXX", "c++"), "-O3", "-std=c++17", "-ffp-contract=off",
                    "-shared", "-fPIC", str(HERE / "collide.cpp"), "-o", str(lib)], check=True)
    solver = ct.CDLL(str(lib))
    i, d, p = ct.c_int, ct.c_double, ct.c_void_p
    solver.start.argtypes = [i, d, d, i, d, d, d, p, d, p, p]
    solver.advance.argtypes = [i, d, d, i, p, p]
    solver.inspect.argtypes = [i, d, d, i, i, p, p, i, p, p]
    solver.start.restype = solver.advance.restype = solver.inspect.restype = None
    return solver


def profile():
    """Solve f'' + f'/r - f/r² + (1-f²)f = 0 with a tridiagonal Newton step."""
    r = DR * np.arange(round(640/DR) + 1)
    f = r / np.sqrt(2 + r*r)
    f[-1] = 1 - .5/r[-1]**2
    j = np.arange(1, len(r)-1)
    left, right = 1 - .5/j, 1 + .5/j
    lo, hi = left.tolist(), right.tolist()
    for _ in range(15):
        u = f[1:-1]
        rhs = left*f[:-2] + right*f[2:] - (2+1/j**2)*u + DR**2*(1-u*u)*u
        if np.max(np.abs(rhs)) < 3e-15:
            assert np.min(np.diff(f)) > -1e-10 and .58 < f[1]/DR < .59
            return f
        main = (2 + 1/j**2 + DR**2*(3*u*u-1)).tolist()
        delta = rhs.tolist()
        for k in range(1, len(main)):
            a = lo[k]/main[k-1]
            main[k] -= a*hi[k-1]
            delta[k] += a*delta[k-1]
        delta[-1] /= main[-1]
        for k in range(len(main)-2, -1, -1):
            delta[k] = (delta[k]+hi[k]*delta[k+1])/main[k]
        u += delta
    raise ArithmeticError("Stationary profile failed to converge")


def trials():
    # grid, h, L, end, second winding (0 for vacuum), speed, impact, rotation in degrees
    for sign in (-1, 1):
        for v in (0, .25, .5, .75, .90, .97, -.75):
            yield "main", .125, 68, 24, sign, v, 0, 0
        yield "main", .125, 68, 24, sign, .75, 6, 0
    yield "main", .125, 68, 24, 0, 0, 0, 0
    for grid, h, L, end, angle in (("coarse", .25, 68, 24, 0), ("rotated", .125, 68, 24, 45),
                                    ("wide", .125, 84, 32, 0), ("fine", .0625, 68, 24, 0),
                                    ("finest", .03125, 44, 12, 0)):
        for sign in (-1, 1):
            for speed in ((.97,) if grid == "finest" else (.75, .97)):
                yield grid, h, L, end, sign, speed, 0, angle


def square(x, y, radius, h, n):
    """Visit all grid crossings, so each side segment interpolates linearly."""
    def cuts(mid):
        lo, hi = mid-radius, mid+radius
        steps = np.arange(math.floor(lo/h-.5)+1, math.ceil(hi/h-.5))
        return np.r_[lo, (steps+.5)*h, hi]
    a, b = cuts(x), cuts(y)
    xx = np.r_[a[:-1], np.full(len(b)-1, a[-1]), a[:0:-1], np.full(len(b)-1, a[0])]
    yy = np.r_[np.full(len(a)-1, b[0]), b[:-1], np.full(len(a)-1, b[-1]), b[:0:-1]]
    i, j = yy/h + n/2 - .5, xx/h + n/2 - .5
    row, col = np.floor(i).astype(int), np.floor(j).astype(int)
    return xx, yy, row, col, i-row, j-col


def probe(field, contour, output, tag):
    xx, yy, i, j, a, b = contour
    z = ((1-a)*((1-b)*field[i,j]+b*field[i,j+1])
         + a*((1-b)*field[i+1,j]+b*field[i+1,j+1]))
    if output:
        output.writerows((*tag, k, x, y, w.real, w.imag)
                         for k, (x, y, w) in enumerate(zip(xx, yy, z)))
    end = np.roll(z, -1)
    d = end-z
    t = np.clip(-(z.conj()*d).real / np.maximum(np.abs(d)**2, 1e-300), 0, 1)
    lower = float(np.abs(z+t*d).min())
    steps = np.angle(z.conj()*end)
    jump = float(np.max(np.abs(steps)))
    count = float(steps.sum()/(2*np.pi))
    valid = lower >= .01 and jump < .85*np.pi and abs(count-round(count)) < 1e-8
    return (round(count) if valid else None), lower, jump


def match(left, right, h):
    """Use a candidate only if both subdivisions give a unique counterpart."""
    if len(left) != len(right):
        return None
    if not len(left):
        return right
    d = left[:, None, :] - right[None, :, :]
    pairs = (d[:,:,2] == 0) & (np.hypot(d[:,:,0], d[:,:,1]) <= h/2)
    if np.all(pairs.sum(0) == 1) and np.all(pairs.sum(1) == 1):
        return right[np.argmax(pairs, axis=1)]
    return None


def identify(field, h, sign, angle, out, hits, outer_q, cores, loops, tag):
    n0, n1, bad = map(int, out[13:16])
    if max(n0, n1) > CAP:
        raise ArithmeticError("Increase detector capacity")
    left, right = hits[0,:n0], hits[1,:n1]
    paired = match(left, right, h) if not bad else None
    gap = far = axis = None
    state = "unresolved"
    if paired is None:
        for k in range(max(n0, n1)):
            cores.writerow((*tag, k, *(left[k] if k<n0 else [None]*3),
                            *(right[k] if k<n1 else [None]*3), *([None]*6)))
    elif not n0:
        if outer_q == 0 and out[8] > .03:
            state = "clear"
    else:
        mid = (left+paired)/2
        points = mid[:,:2]
        distances = np.max(np.abs(points[:,None,:]-points[None,:,:]), axis=2)
        np.fill_diagonal(distances, np.inf)
        verified = outer_q == sum(mid[:,2])
        for k, (x, y, turn) in enumerate(mid):
            r = min(.75, distances[k].min()/3, 16-h/2-max(abs(x), abs(y)))
            if r >= 2*h:
                contour = square(x, y, r, h, len(field))
                q, low, jump = probe(field, contour, loops, (*tag, "core"+str(k)))
            else:
                r = q = low = jump = None
            cores.writerow((*tag, k, *left[k], *paired[k], x, y, r, q, low, jump))
            verified &= q == turn
        if verified:
            state = "other"
            if n0 == 2 and sorted(mid[:,2]) == [sign, 1]:
                state = "pair"
                direction = points[1]-points[0]
                gap = math.hypot(*direction)
                far = float(np.max(np.hypot(*points.T)))
                cosine = abs(direction @ [math.cos(angle), math.sin(angle)])/gap
                axis = math.degrees(math.acos(min(1., cosine)))
    return n0, n1, bad, state, gap, far, axis


def events(rows, dt):
    pairs = [r for r in rows if r["state"] == "pair"]
    nearest = min(pairs, key=lambda r:r["gap"], default={})
    contact = next((b["t"] for a,b in zip(pairs,pairs[1:])
                    if b["far"] < 1 and b["gap"] < a["gap"]), None)
    outgoing = next((b for a,b in zip(pairs,pairs[1:])
                     if a["gap"] < 4 <= b["gap"]), {})
    clear = duration = back = returned = None
    start = opening = None
    for r in rows:
        if contact is None or r["t"] < contact:
            continue
        if r["state"] == "clear":
            if start is None:
                start = r["t"]
            if r["t"]-start >= .25 and (clear is None or start == clear):
                clear, duration = start, r["t"]-start
        else:
            start = None
        if clear is None or returned is not None:
            continue
        if r["state"] != "pair" or r["far"] >= 8:
            opening = back = None
        elif r["gap"] < 4:
            if back is None:
                back = r["t"]
            opening = None
        elif back is not None:
            if opening is None:
                opening = r["t"]
            if r["t"]-opening >= .25:
                returned = opening
    balances = []
    for radius in ("4","16"):
        def energy(r):
            return sum(r[k+radius] for k in "kgu")
        balances.append(max(abs(energy(r)-energy(rows[0])+r["w"+radius]) for r in rows))
    return (nearest.get("gap"), nearest.get("t"), contact, clear, duration,
            back if returned is not None else None, returned, outgoing.get("t"), outgoing.get("axis"),
            pairs[-1]["t"] if pairs else None, sum(r["state"]=="unresolved" for r in rows), *balances)


HISTORY = ("case t k4 g4 u4 p4 w4 k16 g16 u16 p16 w16 lower slab re im vr vi "
           "outer low_outer jump_outer one low_one jump_one half low_half jump_half "
           "n0 n1 ambiguous state gap far axis").split()


def trial(solver, f, number, params, history, cores, loops, summary):
    grid, h, L, end, sign, v, impact, degrees = params
    dt = h/2
    n, inner, outer, steps = round(2*L/h), round(4/h), round(16/h), round(end/dt)
    angle = math.radians(degrees)
    assert outer+steps+3 < n/2 and (math.sqrt(2)*L+6+abs(impact))/math.sqrt(1-v*v) < (len(f)-3)*DR
    now = np.empty((n,n,2))
    old = np.empty_like(now)
    solver.start(n,h,dt,sign,v,impact,angle,f.ctypes.data,DR,now.ctypes.data,old.ctypes.data)
    out = np.empty(17)
    hits = np.empty((2,CAP,3))
    fixed = {name:square(0,0,r,h,n) for name,r in (("outer",16-h/2), ("one",1.), ("half",.5))}
    rows = []
    flux = np.zeros(2)
    for j in range(steps+1):
        t = j*dt
        solver.inspect(n,h,dt,inner,outer,now.ctypes.data,old.ctypes.data,CAP,hits.ctypes.data,out.ctypes.data)
        if out[8] < 0 or not np.all(np.isfinite(out)):
            raise ArithmeticError("Nonfinite evolution")
        if j:
            flux += (dt/2)*(previous+out[[3,7]])
        previous = out[[3,7]]
        field = now.view(np.complex128)[:,:,0]
        save = loops if t in (0,6,8,12,end) else None
        readings = []
        for name, contour in fixed.items():
            write = save if name!="outer" or j==0 else None
            readings.extend(probe(field,contour,write,(number,t,name)))
        result = identify(field,h,sign,angle,out,hits,readings[0],cores,save,(number,t))
        row = (number,t,*out[:4],flux[0],*out[4:8],flux[1],out[8],out[16] if j else None,
               *out[9:13],*readings,*result)
        history.writerow(row)
        rows.append(dict(zip(HISTORY,row,strict=True)))
        if j < steps:
            solver.advance(n,h,dt,outer+2+steps-j-1,now.ctypes.data,old.ctypes.data)
            old, now = now, old
    result = events(rows, dt)
    summary.writerow((number,*params,dt,*result))
    print(number, params, "contact, empty, duration, return, separation 4", result[2:7], flush=True)


def main():
    solver = compile_solver()
    f = profile()
    with ExitStack() as stack:
        def table(filename, columns):
            w = csv.writer(stack.enter_context((HERE/filename).open("w",newline="")),lineterminator="\n")
            w.writerow(columns.split())
            return w
        history = table("history.csv", " ".join(HISTORY))
        cores = table("cores.csv", "case t index x0 y0 s0 x1 y1 s1 x y radius local low jump")
        loops = table("loops.csv", "case t name index x y re im")
        summary = table("trials.csv", "case grid h L end second speed impact degrees dt nearest t_nearest "
                        "contact empty duration back returned t4 angle4 last_pair unresolved balance4 balance16")
        for number, params in enumerate(trials(),1):
            trial(solver,f,number,params,history,cores,loops,summary)


if __name__ == "__main__":
    main()
