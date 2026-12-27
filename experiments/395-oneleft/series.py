"""Supply proposed Fourier polynomials. The detailed audit checks these as witnesses."""
from functools import lru_cache
from math import comb


M, P, S = 192, 18, 5*2**96
WIDTH = 2*M+1
BYTES = 41
BASE = 1 << (8*BYTES)
HALF = BASE//2


@lru_cache(maxsize=6)
def bias(length):
    return HALF*((BASE**length-1)//(BASE-1))


def encode(values):
    data = b"".join((x+HALF).to_bytes(BYTES, "little") for x in values)
    return int.from_bytes(data, "little") - bias(len(values))


def decode(number, length):
    data = (number+bias(length)).to_bytes(length*BYTES, "little")
    return [int.from_bytes(data[j:j+BYTES], "little")-HALF
            for j in range(0, len(data), BYTES)]


def check_packing():
    assert (P+1)**2 * WIDTH**2 * (2*S)**3 < 2**324 < HALF
    for a in ([2*S, -S, -2*S], [-2*S, 1, 2*S]):
        b = [-1, 0, 2*S, -2*S]
        c = [2*S, -2*S]
        expected = [0]*(len(a)+len(b)+len(c)-2)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                for k, z in enumerate(c):
                    expected[i+j+k] += x*y*z
        assert decode(encode(a)*encode(b)*encode(c), len(expected)) == expected


def launch():
    field, speed = [0]*WIDTH, [0]*WIDTH
    field[M] = field[M+2] = S//10
    for k in range(49):
        m = M + 2*k - 47
        field[m] -= (S >> 51)*comb(48, k)
        speed[m] -= (S >> 55)*comb(48, k)
    for j in range(24):
        scale = (S >> (4*j+1))*comb(2*j, j)
        for k in range(2*j+1):
            m = M + 2*(k-j)
            coefficient = scale*comb(2*j, k)
            field[m+2] += coefficient
            field[m] -= coefficient
    return field, speed


def propose(field, speed):
    """Order a needs only coefficients already chosen in orders 0 through a+1."""
    w, cubic = [field, speed], []
    u, reverse, density = [], [], []
    for a in range(P-1):
        assert all(abs(x) <= 2*S for x in w[a])
        u.append(encode(w[a]))
        reverse.append(encode(w[a][::-1]))
        density.append(sum(u[j]*reverse[a-j] for j in range(a+1)))
        product = sum(density[j]*u[a-j] for j in range(a+1))
        d = decode(product, 6*M+1)
        cubic.append(d)
        div = 4096*S*S*(a+1)*(a+2)
        result = []
        for k, m in enumerate(range(-M, M+1)):
            linear = 256*(a+1)*w[a+1][k] + (m*m-64)*w[a][k]
            result.append((div//2-S*S*linear-64*d[k+2*M])//div)
        w.append(result)
    assert all(abs(x) <= 2*S for row in w[-2:] for x in row)
    return w, cubic, decode(density[0], 4*M+1)


def steps():
    field, speed = launch()
    for _ in range(160):
        w, cubic, density = propose(field, speed)
        yield w, cubic, density
        field = [sum(column) for column in zip(*w)]
        speed = [sum(a*x for a, x in enumerate(column)) for column in zip(*w)]
