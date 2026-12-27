"""Release filled, unwound clouds with internal rotation. Run python run.py 10."""
from concurrent.futures import ThreadPoolExecutor
import csv
import os

import numpy as np

from binding import HERE
from disturb import noise
from release import compile_solver, pieces
from tracker import pose
from winding import controls, local, scan


Q = 500
SEEDS = (1, 2, 3, 4)
BASE = (.75, 30)
CASES = (("round", 4), ("round", 4.5), ("stretch", 4.5), ("shear", 4.5),
         ("flat", 4.5), ("rough", 4.5), ("offset", 4.5))
KEYS = "h width kind g seed"
HISTORY = ("time q_total energy moving12 x y z gap elongation peak_power "
           "center_ratio pieces50 pieces25 faces resolved unit best_min best_id best_turn z_turn "
           "local_count local_best px py pz moving6 mean_re mean_im coherence "
           "jz_over_q jz12_over_q separation small8 large8")


def cases():
    for seed in SEEDS:
        for kind, g in CASES:
            yield *BASE, kind, g, seed
    for h, width in ((.5, 30), (.75, 39)):
        for kind, g in CASES:
            yield h, width, kind, g, 1


def initial(coord, kind, seed):
    """The phase is a single real function on the whole box, with no cuts or holes."""
    h = coord[1]-coord[0]
    x, y, z = coord[:, None, None], coord[None, :, None], coord[None, None, :]
    if kind in ("round", "rough", "flat"):
        d = (x*x+y*y+z*z)/9**2
        phase = 0.
    else:
        a, b = x/12, y/6
        d = a*a+b*b+(z/10)**2
        if kind == "shear":
            phase = 1.2*a*b
        elif kind == "stretch":
            phase = .6*(a*a-b*b)
        elif kind == "offset":
            phase = np.tanh(x/2.4)*(1.5+2.4*np.tanh(y/16))
        else:
            raise ValueError(kind)
    aa, pp, _ = noise(coord, seed)
    phase = phase + (1.8 if kind == "rough" else .35)*pp
    amplitude = np.exp(-.5*d)*(1+.1*np.tanh(aa))
    amplitude *= np.sqrt(Q/(h**3*np.sum(amplitude**2)))
    assert amplitude.min() > 0 and 4.5*amplitude.max()**2 < 1
    jump = max(abs(np.diff(phase, axis=i)).max() for i in range(3))
    assert jump < np.pi/2
    u = np.ones_like(amplitude) if kind == "flat" else np.sqrt(1-4.5*amplitude**2)
    return np.array([u, np.zeros_like(u), amplitude*np.cos(phase), amplitude*np.sin(phase)]), jump


def energy(f, speed, h, g):
    p = f[2]**2+f[3]**2
    d = 1-f[0]**2-f[1]**2
    potential = (d-g*p)**2/4 + p/2 + (16-g*g)*p**2/4
    bonds = sum(np.sum(np.diff(f, axis=k)**2) for k in (1, 2, 3))
    return h**3*(potential.sum()+.5*np.sum(speed**2))+.5*h*bonds


def orbital(f, speed, coord, mask=None):
    """Canonical z angular momentum about the box center, optionally in a region."""
    h = coord[1]-coord[0]
    x, y = coord[:, None, None], coord[None, :, None]
    total = 0.
    for field, vel in zip(f, speed):
        if not np.any(vel):
            continue
        if mask is not None:
            vel = vel*mask
        # Mirrored ghost cells, consistent with the wave solver.
        dx = np.diff(field, axis=0)
        dy = np.diff(field, axis=1)
        total += np.sum(x*dy*(vel[:, 1:]+vel[:, :-1]))
        total -= np.sum(y*dx*(vel[1:]+vel[:-1]))
    return .5*h*h*total


def distances(coord, center):
    x, y, z = [(coord-c)**2 for c in center]
    return x[:, None, None]+y[None, :, None]+z[None, None, :]


def pair(p, q, coord):
    """Two largest half-power regions by integrated power. Keep their spheres disjoint."""
    high = np.pad(p >= p.max()/2, 1)
    n = len(high)
    cells = set(np.flatnonzero(high).tolist())
    regions = []
    while cells:
        component = [cells.pop()]
        for i in component:
            for d in (1, -1, n, -n, n*n, -n*n):
                if i+d in cells:
                    cells.remove(i+d)
                    component.append(i+d)
        xyz = np.array(np.unravel_index(component, high.shape))-1
        weight = p[tuple(xyz)]
        regions.append((weight.sum(), coord[xyz]@weight/weight.sum()))
    regions.sort(key=lambda r: r[0], reverse=True)
    a, b = regions[0][1], regions[1][1]
    separation = np.linalg.norm(a-b)
    width = len(coord)*(coord[1]-coord[0])/2
    if separation < 16 or max(abs(a).max(), abs(b).max())+8 > width:
        return separation, None, None
    shares = [q[distances(coord, c) <= 8**2].sum()/Q for c in (a, b)]
    return separation, *sorted(shares)


def run(step, case, prepared=None, end=240):
    h, width, kind, g, seed = case
    n = round(2*width/h)
    coord = (np.arange(n)+.5)*h-width
    dt = .25 if h == .75 else .2
    f, jump = initial(coord, kind, seed) if prepared is None else prepared
    speed = np.zeros_like(f)
    speed[2], speed[3] = -f[3], f[2]
    angular = orbital(f, speed, coord)
    e0 = energy(f, speed, h, g)
    start = (*case, dt, jump, angular/Q, e0/Q)

    def advance(cur, old, steps):
        step(n, h, dt, 0., steps, cur.ctypes.data, old.ctypes.data, g)
        return (old, cur) if steps % 2 else (cur, old)

    old = f.copy()
    advance(f, old, 1)
    old += f
    old *= .5
    old -= dt*speed
    del speed
    stride = round(2/dt)
    assert abs(stride*dt-2) < 1e-10
    normal = np.array([0., 0., 1.])
    rows, images = [], []
    for time in range(0, end+1, 2):
        if time:
            f, old = advance(f, old, stride)
        q = (old[2]*f[3]-old[3]*f[2])*(h**3/dt)
        total = q.sum()
        if not abs(total-Q) < 1e-9*Q:
            raise ArithmeticError((case, time, total))
        p = f[2]**2+f[3]**2
        peak = p.max()
        center, normal, gap, elongation = pose(p, coord, normal)
        r2 = distances(coord, center)
        inside = r2 <= 12**2
        share = q[inside].sum()/Q if abs(center).max()+12 <= width else None
        near = r2 <= 6**2
        inner = q[near].sum()/Q
        mean_v = f[2:, near].mean(axis=1)
        coherence = np.hypot(*mean_v)/np.sqrt(p[near]).mean()
        metrics = scan(f[2:], h, center)
        detail = local(f[2:], h, center) if metrics[0] else (0, 0., None, None, None)
        i, j, k = np.clip(np.rint(center/h+(n-1)/2).astype(int), 0, n-1)
        e = angular_all = angular_inner = None
        if time % 40 == 0:
            nxt = old.copy()
            advance(f, nxt, 1)
            vel = (nxt-old)/(2*dt)
            e = energy(f, vel, h, g)
            angular_all = orbital(f, vel, coord)/Q
            if share is not None:
                angular_inner = orbital(f, vel, coord, inside)/Q
            del nxt, vel
        half, quarter = pieces(p, peak/2), pieces(p, peak/4)
        lobes = (None, None, None)
        if (kind == "offset" or prepared is not None) and half > 1 and quarter > 1:
            lobes = pair(p, q, coord)
        rows.append((*case, time, total, e, share, *center, gap, elongation,
                     peak, p[i,j,k]/peak, half, quarter, *metrics, *detail, inner,
                     *mean_v, coherence, angular_all, angular_inner, *lobes))
        if (h, width) == BASE:
            images.append(h*p.sum(axis=2))
    if images:
        np.savez_compressed(HERE/f"cloud-{kind}-{g}-{seed}.npz", power=images)
    print(f"Cloud {case} completed.", flush=True)
    return start, rows


def write(file, header):
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow((KEYS+" "+header).split())
    def append(row):
        writer.writerow([x if x is None or isinstance(x, str) else f"{x:.12g}" for x in row])
    return append


def main():
    controls()
    step = compile_solver()
    with (HERE/"starts.csv").open("w", newline="") as starts, (HERE/"history.csv").open("w", newline="") as history:
        start_row = write(starts, "dt max_jump jz_over_q e_over_q")
        data_row = write(history, HISTORY)
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "3"))) as pool:
            for start, rows in pool.map(lambda c: run(step, c), cases()):
                start_row(start)
                for row in rows:
                    data_row(row)
                starts.flush()
                history.flush()


if __name__ == "__main__":
    main()
