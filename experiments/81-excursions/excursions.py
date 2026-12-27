"""Try to break the net dip count. Run python run.py 81."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import os
from pathlib import Path

import numpy as np

import slips


HERE = Path(__file__).resolve().parent
PROBES = "j4 j4shift j8 j8shift j16 j16shift"


def settings():
    for strength in (4.3, 4.5, 4.7, 4.9, 5.1, 5.3):
        cases = [("main", .16)]
        if strength in (4.5, 5.1):
            cases.extend([("narrow", .16), ("wide", .16), ("cubic", .16),
                          ("lower", .14), ("higher", .18)])
        if strength == 4.5:
            cases.extend([("mirror", .16), ("symmetric", .16)])
        for kind, gamma in cases:
            for h in (.125, .0625):
                yield h, .4*h, gamma, strength, kind


def launch(h, strength, kind):
    if kind not in ("narrow", "wide", "cubic"):
        return slips.launch(h, strength, kind)
    x = (np.arange(round(256/h))+.375)*h-32

    def change(y):
        s = np.clip(y, 0., 1.)
        if kind == "cubic":
            return s**2*(3-2*s)
        return s**3*(10+s*(-15+6*s))

    width = {"narrow":2, "wide":8, "cubic":4}[kind]
    speed = change(.5+x/width)-change((x-66)/144)
    speed -= speed.mean()
    return speed*(np.linalg.norm(slips.launch(h, strength, "main"))/np.linalg.norm(speed))


def estimates(u, h):
    current = (u.conj()*(np.roll(u, -1)-np.roll(u, 1))).imag/(2*h)
    for m in (4, 8, 16):
        stride = len(u)//m
        for shift in (0, stride//2):
            sites = slice(shift, None, stride)
            magnitude = abs(u[sites])
            if magnitude.min() < .7:
                yield None
            else:
                yield 256*np.mean(current[sites]/magnitude**2)/(2*np.pi)


def trial(kernel, key):
    _, h, dt, gamma, strength, kind = key
    speed = launch(h, strength, kind)
    end, early, stride = (round(t/dt) for t in (640, 120, 4))
    history = np.empty((early+1+(end-early)//stride, 4))
    patches = np.empty((slips.CAP, 15))
    metrics = np.empty(8)
    u, v = np.empty(len(speed), complex), np.empty(len(speed), complex)
    arrays = speed, history, patches, metrics, u, v
    assert all(x.flags.c_contiguous for x in arrays)
    count = kernel(len(speed), h, dt, gamma, end, early, stride, slips.CAP,
                   *(x.ctypes.data for x in arrays))
    if count < 0:
        raise ArithmeticError(("Patch overflow or nonfinite field", key, count))
    assert history[-1, 0] == end
    summary = (*key, .5*h*np.sum(speed**2), *metrics, slips.energy(u, v, h),
               int(history[-1, -1]), *estimates(u, h))
    print("Measured", key, flush=True)
    return summary, history, patches[:count].copy(), (u.real, u.imag, v.real, v.imag)


def main():
    kernel = slips.compile_ring()
    with ExitStack() as stack:
        def table(name, header):
            file = stack.enter_context((HERE/(name+".csv")).open("w", newline=""))
            writer = csv.writer(file, lineterminator="\n")
            writer.writerow(header.split())
            return writer

        trials = table("trials", slips.TRIAL+" "+PROBES)
        history = table("history", slips.HISTORY)
        events = table("events", slips.EVENTS)
        final = table("final", slips.FINAL)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        keys = [(i, *case) for i, case in enumerate(settings())]
        for summary, samples, patches, channels in pool.map(lambda k: trial(kernel, k), keys):
            i = summary[0]
            trials.writerow(summary)
            history.writerows((i, int(t), dip, edge, int(n)) for t, dip, edge, n in samples)
            events.writerows((i, *map(int, p[:7]), *p[7:]) for p in patches)
            final.writerows((i, name, " ".join(map(str, values)))
                            for name, values in zip(("ur","ui","vr","vi"), channels, strict=True))


if __name__ == "__main__":
    main()
