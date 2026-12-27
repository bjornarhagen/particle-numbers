"""381. Verify 378's first selected pair on 288 characteristic cells per layer."""
from collections import Counter
from contextlib import ExitStack
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
import importlib.util
import os
from pathlib import Path
import signal
import subprocess
import sys


HERE = Path(__file__).resolve().parent
S, SCALE = 2**116, 2**128
WORDS = (
    "000110111111001110001001111110001110110001001110001001000000001110110110",
    "001101111110001110010001101110001101100000001110010010000010011111101110",
)


def source(alias, experiment, original):
    local = HERE/alias
    return local if local.is_file() else HERE.parent/experiment/original


def load(alias, experiment, original):
    path = source(alias, experiment, original)
    spec = importlib.util.spec_from_file_location(Path(alias).stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(module)
    return module


base = load("pulses351.py", "351-pulses", "pulses.py")
assert (base.S, base.SCALE) == (S, SCALE)
MARKER = base.MASK


def observations():
    b = "011101001101100100000111"
    with source("masks378.csv", "378-screenwaves", "masks.csv").open(newline="") as f:
        entry, = [row for row in csv.DictReader(f) if row["pair"] == "1"]
    assert (entry["l"], entry["d"], entry["bits"]) == ("0", "17", b)
    assert (entry["C"], entry["D"]) == WORDS
    for text, sign in zip(WORDS, (1, -1)):
        ids = [(3*j+sign*k) % 72 for j, bit in enumerate(b) if bit == "1" for k in (0, 1, 17)]
        assert len(set(ids)) == len(ids) == 36
        assert text == "".join("1" if i in ids else "0" for i in range(72))
    c, d = WORDS
    assert d not in c+c and d not in (c+c)[::-1]

    def counts(text, i, j=None):
        t = text+text
        out = Counter(t[k]+t[k+i]+("" if j is None else t[k+j]) for k in range(72))
        assert out.total() == 72
        return out

    triples = {}
    for i in range(72):
        assert counts(c, i) == counts(d, i)
        for j in range(72):
            left, right = counts(c, i, j), counts(d, i, j)
            delta = left["111"]-right["111"]
            for k in range(8):
                u = format(k, "03b")
                assert left[u]-right[u] == (-1)**u.count("0")*delta
            triples[i, j] = delta
    best = max(triples, key=lambda pair: abs(triples[pair]))
    assert best == (2, 25) and triples[best] == -3
    assert [F(1, 2)+(F(1, 2)+s)*abs(triples[best])/36 for s in (0, F(1, 2))] == [
        F(13, 24), F(7, 12)]
    j = max(range(72), key=lambda k: abs(triples[1, k]))
    for length in range(1, 73):
        x, y = [Counter((t+t)[i:i+length] for i in range(72)) for t in WORDS]
        assert x.total() == y.total() == 72
        if x != y:
            assert length >= 3
            witness = min(u for u in x.keys() | y.keys() if "1" in u and x[u] != y[u])
            score = F((x | y).total(), 144)
            assert F(1, 2) < score <= 1
            return [j, triples[1, j], length, int(witness, 2), x[witness]-y[witness], score]
    raise AssertionError("shifted masks")


def check_pulse():
    shape = [0, 0, 0, 10, -15, 6]
    integral = sum(F(c, j+1) for j, c in enumerate(shape))
    square = sum(F(a*b, j+k+1) for j, a in enumerate(shape) for k, b in enumerate(shape))
    assert integral == F(1, 2) and square == F(181, 462)
    assert (2*(-4)+2*(32*integral-4))/4 == 4
    assert (3*16+1024*square-256*integral+16)/4 == 16*(16*square-1)
    for ends in ((0, 1), (0, 0), (0, 0)):
        assert (shape[0], sum(shape)) == ends
        shape = [j*a for j, a in enumerate(shape) if j]
        if len(shape) == 5:
            assert shape == [0, 0, 30, -60, 30]
    assert (-4, 32-4) == (-4, 28)


def velocity(part, t):
    if part not in (1, 2):
        return -4
    z = t if part == 1 else 1-t
    return 32*z*z*z*(10-15*z+6*z*z)-4


def check_quarters(parts):
    assert list(map(len, parts)) == [25, 49, 49, 49, 49]
    for k, line in enumerate(parts):
        if k == 2:
            assert line[1] > 0
        elif k == 3:
            assert line[1] < 0
        else:
            assert not any(line[1:]) and line[0] < 0
    assert parts[2] == [(-1)**j*x for j, x in enumerate(parts[3])]


def calibrate():
    check_pulse()
    pi = base.pi_enclosure()
    k = pi.lo*2**120//base.B
    assert pi.hi*2**120 < (k+1)*base.B
    h = pi/36
    values = [(h/8).fixed(), (h*h/4).fixed()]
    grids = {}
    for p in (24, 48):
        nodes, c, d = base.matrices(p)
        grids[p] = nodes, c
        values.extend([p, *(x.fixed() for x in nodes)])
        for matrix in c, d:
            values.extend(x.fixed() for row in matrix for x in row)
    parts = []
    for part in range(-1, 4):
        nodes, matrix = grids[24 if part == -1 else 48]
        data = [h*velocity(part, x) for x in nodes]
        parts.append([sum(a*b for a, b in zip(data, row)).fixed() for row in matrix])
    check_quarters(parts)
    try:
        check_quarters([parts[0], parts[1], parts[3], parts[2], parts[4]])
    except AssertionError:
        pass
    else:
        raise AssertionError("swapped quarters")
    for _ in WORDS:
        values.extend(x for line in parts for x in line)
    return k, values


def proposer(masks):
    trial = load("diamonds.py", "349-diamonds", "diamonds.py")

    def launch(m, part, h, nodes, matrix):
        def G(t):
            return t**4*(Decimal("2.5")-3*t+t*t)

        def primitive(t):
            value = -4*t
            if part == 1:
                value += 32*G(t)
            elif part == 2:
                value += 32*(Decimal(".5")-G(1-t))
            return value*h/2

        integral = [primitive(t) for t in nodes]
        v = [h*velocity(part, t) for t in nodes]
        return integral, [sum(x*y for x, y in zip(row, v)) for row in matrix]

    trial.mask = lambda: " ".join(masks)
    trial.initial = launch
    with localcontext() as ctx:
        ctx.prec = 103
        return trial.prepare(trial.pi_value()/36).encode()


def prefix(maps, masks):
    magnitudes = [0, 1]
    for a in (2**58, 2**64, S, 16*S):
        magnitudes.extend(x for x in (a-1, a, a+1) if x <= 16*S)
    products = [x*y//S for a in magnitudes for b in magnitudes
                for x in (a, -a) for y in (b, -b)]
    assert len(products) == 676 and MARKER not in masks
    # 351's constructor consumes its own mask as a fixed marker.
    # The verifier removes it and accepts only the new pair in the next line.
    header = [*maps, MARKER, *products, 351]
    return (" ".join(map(str, header))+"\n"+" ".join(masks)+" 381\n").encode()


def stream(maps, masks, reverse=False):
    cwd = Path.cwd()
    if HERE.parent.name == "experiments" and cwd in (HERE, HERE.parent, HERE.parent.parent):
        raise RuntimeError("Run the stream from a scratch build.")
    setup = prefix(maps, masks)
    proposals = proposer(masks)
    pending = []
    running = False

    def interrupted(sig, frame):
        # Defer during creation and cleanup. During the long stream stop both children.
        pending.append(sig)
        if running:
            raise SystemExit(128+sig)

    def check_signal():
        if pending:
            raise SystemExit(128+pending[0])

    def finish(proc):
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        for handle in (proc.stdin, proc.stdout):
            if handle is not None and not handle.closed:
                try:
                    handle.close()
                except BrokenPipeError:
                    pass

    with ExitStack() as stack:
        for sig in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
            stack.callback(signal.signal, sig, signal.signal(sig, interrupted))
        binaries = []
        for name in ("trial", "certify"):
            path = cwd/("particle-numbers-381-twomovies-"+name)
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o700)
            stack.callback(path.unlink, missing_ok=True)
            os.close(fd)
            args = [os.environ.get("CXX", "c++"), "-std=c++17", "-O3", "-pipe"]
            if name == "certify" and reverse:
                args.append("-DREVERSE")
            subprocess.run([*args, HERE/(name+".cpp"), "-o", path], check=True)
            check_signal()
            binaries.append(path)
        proof = subprocess.Popen([binaries[1]], stdin=subprocess.PIPE, stdout=subprocess.PIPE)
        stack.callback(finish, proof)
        proof.stdin.write(setup)
        proof.stdin.flush()
        trial = subprocess.Popen([binaries[0]], stdin=subprocess.PIPE, stdout=proof.stdin)
        stack.callback(finish, trial)
        try:
            running = True
            check_signal()
            proof.stdin.close()
            trial.stdin.write(proposals)
            trial.stdin.close()
            raw = proof.stdout.read()
            assert proof.wait() == 0 and trial.wait() == 0, "381 stream failed"
        finally:
            running = False
    check_signal()
    layers, terminal = [], []
    for line in raw.splitlines():
        tag, *data = line.split()
        assert tag in (b"L", b"P")
        (layers if tag == b"L" else terminal).append(list(map(int, data)))
    assert len(layers) == 1010 and len(terminal) == 42048
    return layers, terminal


def generate():
    cameras = observations()
    print("381 cameras", cameras, "misses", [label for label, passed in
          (("adjacent", cameras[1] != 0), ("length", cameras[2] == 3)) if not passed], flush=True)
    k, maps = calibrate()
    h, upper = F(k, 36*2**120), F(k+1, 36*2**120)
    base.challenge(h, upper)
    layers, terminal = stream(maps, WORDS)
    points = iter(terminal)
    decisions = []
    for m, word in enumerate(WORDS, 1):
        base.MASK = word
        rows = layers[505*(m-1):505*m]
        lengths = [25+24*int(word[j//4]) for j in range(288)]
        for n, row in enumerate(rows):
            assert row[:2] == [m, n] and 352800 <= row[2] <= 435744
            assert row[2] == sum(lengths[j]*lengths[(j-n) % 288] for j in range(288))
            assert n == 0 or not any(row[7:10])
        y = base.steps(rows, h, upper)
        j, winding, disks = base.endpoint(points, m, h)
        e = base.energy(j, y, h)
        decisions.append([m, j, e, y, winding, *cameras])
        safe = all(row[12]*4096 < SCALE for row in rows)
        barrier = safe and 1000*e < 939*SCALE
        tests = {"turn": safe and disks and winding == m-1, "barrier": barrier,
                 "energy": safe and 100*e < (6 if m == 1 else 79)*SCALE,
                 "error": safe and 40000*y < SCALE, "tight": safe and 10**8*y < SCALE}
        print("381", m, "Y", y/SCALE, "energy", e/SCALE, "polygon", winding,
              "protected", barrier and disks, "misses", [t for t in tests if not tests[t]])
    assert next(points, None) is None
    return layers, terminal, decisions


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    header = (*base.HEADERS[:2], base.HEADERS[2]+" j adjacent K word delta score")
    for name, cols, rows in zip(base.NAMES, header, generate(), strict=True):
        with (HERE/name).open("w", newline="", encoding="ascii") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(cols.split())
            writer.writerows(rows)
