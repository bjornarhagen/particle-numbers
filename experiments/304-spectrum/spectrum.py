"""304. Time overlaps followed by sampling around the reference ring."""
from cmath import exp
import csv
from math import fsum, pi, sin, sqrt, tanh, tau
from operator import mul
from pathlib import Path

HERE = Path(__file__).resolve().parent


def modes(M, n, N):
    roots = [exp(-1j*pi*j/N) for j in range(2*N)]
    # The jth midpoint has numerator 2j+1 over denominator 2N.
    return [[roots[(s*d) % (2*N)] for s in range(1, 2*N, 2)]
            for d in (k*k-n for k in range(1, M+1))]


def read(bank, phase):
    M, N = len(bank), len(phase)
    incident = [exp(1j*g) for g in phase]
    c = [sum(map(mul, incident, row))/N for row in bank]
    ring = [sum(z*exp(1j*tau*k*j/M) for k, z in enumerate(c, 1))/sqrt(M)
            for j in range(M)]
    X = sqrt(M)*abs(ring[0])
    Y = fsum(abs(z)**2 for z in ring)
    peak = max(map(abs, phase))
    rms = sqrt(fsum(g*g for g in phase)/N)

    def decide(value, cutoff):
        return "?" if abs(value-cutoff) <= 1e-8 else int(value > cutoff)
    return (*(f"{v:.12f}" for v in (peak, rms, X, Y)), decide(X, 2/pi), decide(Y, .5))


def contrasts():
    for M in (4, 8, 16, 32, 64):
        for n in (1, 2):
            for N in (4*M*M, 8*M*M):
                bank = modes(M, n, N)
                key = M, n, N
                yield (*key, "zero", *read(bank, [0]*N))
                sine = [sin(pi*j/N)/6 for j in range(1, 2*N, 2)]
                yield (*key, "sine", *read(bank, sine))
                W = [-sum(column).imag for column in zip(*bank)]
                sign = -1 if n == 1 else 1
                for a in (.5, 1, 2):
                    g = [sign*a*w/(M*(1+w*w/M**1.5)) for w in W]
                    yield (*key, a, *read(bank, g))


def thresholds():
    M, n, N = 4, 1, 256
    bank = modes(M, n, N)
    for K in (2, 16):
        for offset in (-.01, 0, .01):
            g = [(pi/4+offset)*tanh(K*sin(pi*M*M*j/N)) for j in range(1, 2*N, 2)]
            yield (M, n, N, K, offset, *read(bank, g))


def save(name, labels, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("M n N "+labels+" max_rad rms_rad X Y X_square Y_square").split())
        writer.writerows(rows)


if __name__ == "__main__":
    save("contrasts.csv", "phase", contrasts())
    save("thresholds.csv", "K offset_rad", thresholds())
