"""Independent two-stage test using the full-step launch and local stencils.

No degree extraction, projection to uniform currents, FFT, or table inside a gate.
Inputs to the second layer are actual complex samples from the first.
"""
import numpy as np
from itertools import product

N, M = 256, 16384
T = 524288
X = np.arange(N)*2*np.pi/N
A = np.arange(M)*2*np.pi/M
DOWN = np.exp(-1j*X)


def send(x, y, bias):
    wires = np.stack([x/abs(x), y/abs(y)])
    edge = np.angle(np.roll(wires, -1, axis=-1)*wires.conj())/(2*np.pi)
    assert np.max(abs(edge)) < .5-1e-11
    # These are exactly the two directions of the outer product.
    # Each is constant in the transverse direction. Mix locally in
    # the nonconstant direction for every one of the original ticks.
    g = np.zeros((4, len(x), N+2))
    g[:2, :, 1:-1] = edge*N
    f = np.empty_like(g)
    block = np.empty((4, len(x), M))
    for k in range(T+M):
        if k >= T:
            block[:, :, k-T] = g[:, :, 1]
        if k == T+M-1:
            break
        g[:, :, 0] = g[:, :, -2]
        g[:, :, -1] = g[:, :, 1]
        r = f[:, :, 1:-1]
        np.add(g[:, :, 2:], g[:, :, :-2], out=r)
        r += 6*g[:, :, 1:-1]
        r *= .125
        r[2:] += r[:2]/M
        g, f = f, g
    p, q, u, v = block
    a, b = np.exp(2j*np.pi*u), np.exp(2j*np.pi*v)
    ring = 1/1024-2+a.real+b.real+1j*(p*a.imag+q*b.imag)/32
    return (ring*np.exp(1j*bias[:, None]*A))[:, ::64]


def source(s, h):
    phi = np.arccos(.8)
    def launch(v):
        return ((1+1j*s*(3*np.cos(v)+8*np.cos(2*v+phi)))
                *(1+6j*h*np.cos(3*v+phi)))
    return ((1-1j)*launch(X)+(1+1j)*launch(X+np.pi))/2


def label(z):
    # Proof audit only at the final output. Count crossings of the positive ray.
    w = np.roll(z,-1,axis=1)
    assert np.min(abs(z)) > 1e-12
    assert np.max(abs(np.angle(z.conj()*w))) <= .49*2*np.pi
    det = (z.conj()*w).imag
    rise = (z.imag <= 0) & (w.imag > 0) & (det > 0)
    fall = (z.imag > 0) & (w.imag <= 0) & (det < 0)
    return (rise.sum(1)-fall.sum(1)).tolist()


def main():
    pairs = list(product(range(2), repeat=2))
    # Unrelated smooth distortions on each input port.
    left = [np.exp(1j*(a*X+2.71*np.cos(16*X))) for a,b in pairs]
    right = [(1+.8*np.sin(X))*np.exp(1j*(b*X-1.3*np.sin(61*X))) for a,b in pairs]
    first_x = np.array([u*DOWN for u in left]+[source(1-2*a,1-2*b) for a,b in pairs])
    first_y = np.array([v*DOWN for v in right]+[np.exp(2j*X)]*4)
    transfer = send(first_x, first_y, np.repeat([0,-1],4))
    third = np.tile(np.array([np.exp(1j*(c*X+1.4*(-1.)**np.arange(N))) for c in range(2)]),
                    (len(transfer),1))
    final = send(transfer.repeat(2,axis=0)*DOWN, third*DOWN, np.zeros(len(third)))
    got = label(final)
    print("NAND followed by NAND", got[:8])
    print("Source XOR followed by NAND", got[8:])
    assert got[:8] == [1-(1-a*b)*c for a,b,c in product(range(2),repeat=3)]
    assert got[8:] == [1-(a^b)*c for a,b,c in product(range(2),repeat=3)]
    print("16 final results passed after two local runs of",T+M-1,"updates.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
