"""Construct a space-time polynomial certificate of a pure-velocity continuum launch."""
import csv
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
LADDER = ((8, 6, 16, 24), (32, 12, 32, 64), (64, 14, 32, 72),
          (96, 16, 64, 80), (144, 18, 64, 88), (192, 20, 64, 96))
INPUTS = (8, 12, 16, 20, 24, 32, 48, 64)
UNIT = 1 << 128


def save(label, fields, rows):
    with (HERE/(label+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def initial(k, rate, scale):
    row = [0]*(2*k+1)
    row[k] = scale
    speed = [0]*(2*k+1)
    for index, part in enumerate((5, 2), 1):
        speed[k+index] = part*scale//(2*rate)
        speed[k-index] = -speed[k+index]
    return row, speed


def slab(k, order, rate, scale, displacement, derivative):
    # Encode a spatial polynomial as a signed integer in a base large
    # enough to recover all cubic coefficients, including negative ones.
    cap = 16*scale
    maximum = ((order+1)*(2*k+1))**2*cap**3
    width = (maximum.bit_length()+8)//8
    unit = 1 << (8*width)
    bias = (unit**(6*k+1)-1)//(unit-1)*(unit//2)
    packed, conjugate, square = [], [], []

    def register(row):
        assert max(map(abs, row)) <= cap
        packed.append(sum(x << (8*width*j) for j, x in enumerate(row)))
        conjugate.append(sum(x << (8*width*j) for j, x in enumerate(reversed(row))))

    coeff = [displacement, derivative]
    register(displacement)
    register(derivative)
    total = 0
    for j in range(3*order+1):
        if j <= 2*order:
            square.append(sum(packed[h]*packed[j-h] for h in
                              range(max(0, j-order), min(j, order)+1)))
        flat = sum(conjugate[h]*square[j-h] for h in
                   range(max(0, j-2*order), min(j, order)+1))
        buf = (flat+bias).to_bytes(width*(6*k+1), "little")
        residual = [1000*(int.from_bytes(buf[z:z+width], "little")-unit//2)
                    for z in range(0, len(buf), width)]
        if j <= order:
            next_row = []
            den = 1000*rate**2*(j+2)*(j+1)*scale**2
            for i, m in enumerate(range(-k, k+1)):
                value = 1000*(m*m-1)*coeff[j][i]
                if j < order:
                    value += 61*rate*(j+1)*coeff[j+1][i]
                loc = i+2*k
                residual[loc] += value*scale**2
                if j+2 <= order:
                    z = (den//2-residual[loc])//den
                    residual[loc] += den*z
                    next_row.append(z)
            if next_row:
                register(next_row)
                coeff.append(next_row)
        total += sum(map(abs, residual))
    M = sum(sum(map(abs, row)) for row in coeff)+scale//32
    lipschitz = max(17, (3*M*M+scale**2-1)//scale**2-17)
    return coeff, total, lipschitz


def propagate(start, delta, cap, rate, scale):
    factor = 8*rate-cap
    if factor <= 0:
        return None
    denominator = 1000*scale**3
    numerator = 8*(rate*denominator*start+UNIT*delta)
    return -(-numerator//(factor*denominator))


def angular(values, k, scale, p):
    derivative = sum(abs((j-k)*a) for j, a in enumerate(values))
    vertices = []
    floor = None
    for quadrant in range(4):
        # Change the numerator of exp(ix) by a quarter turn.
        for j in range(p):
            x, y = p*p-j*j, 2*p*j
            x, y = ((x, y), (-y, x), (-x, -y), (y, -x))[quadrant]
            den = p*p+j*j
            real, imag = values[k], 0
            a, b = 1, 0
            for m in range(1, k+1):
                a, b = x*a-y*b, y*a+x*b
                real = real*den+a*(values[k+m]+values[k-m])
                imag = imag*den+b*(values[k+m]-values[k-m])
            sq = real*real+imag*imag
            bottom = den**k
            if sq*(32*p)**2 <= (bottom*(64*derivative+p*scale))**2:
                return None
            q = (isqrt(sq << 80)//bottom)//scale
            floor = q if floor is None else min(floor, q)
            vertices.append((real, imag))
    turns = 0
    for (x, y), (u, v) in zip(vertices, vertices[1:]+vertices[:1]):
        det = x*v-y*u
        if y <= 0 < v and det > 0:
            turns += 1
        if v <= 0 < y and det < 0:
            turns -= 1
    return turns, floor, derivative


def generate():
    attempts, steps, endpoint = [], [], []
    for index, params in enumerate(LADDER, 1):
        k, order, rate, bits = params
        scale = 1 << bits
        old, speed = initial(k, rate, scale)
        ledger = 0
        prefix = (index, *params)
        trace = []
        for step in range(1, 3*rate//2+1):
            coeff, delta, cap = slab(k, order, rate, scale, old, speed)
            ledger = propagate(ledger, delta, cap, rate, scale)
            trace.append((delta, cap))
            steps.append((index, step, delta, cap, ledger,
                          " ".join(str(x) for row in coeff for x in row)))
            if ledger is None or 48*ledger >= UNIT:
                attempts.append((*prefix, "exact", "growth" if ledger is None else "energy",
                                 step, "", "", "", ""))
                print("153", index, "failed bound at step", step, flush=True)
                break
            old = list(map(sum, zip(*coeff)))
            speed = [sum(i*x for i, x in enumerate(col)) for col in zip(*coeff)]
        else:
            endpoint.extend((index, m-k, value) for m, value in enumerate(old))
            for p in (256, 512, 1024, 2048):
                result = angular(old, k, scale, p)
                if result is None:
                    attempts.append((*prefix, "exact", "angular", step, p, "", "", ""))
                    continue
                attempts.append((*prefix, "exact", "covered", step, p, *result))
                for power in INPUTS:
                    value = UNIT >> power
                    status = "covered"
                    for t, (residual, bound) in enumerate(trace, 1):
                        value = propagate(value, residual, bound, rate, scale)
                        if 48*value >= UNIT:
                            status = "energy"
                            break
                    attempts.append((*prefix, power, status, t, p, *result))
                print("153", index, "covered at", p, "winding", result[0], flush=True)
                return attempts, steps, endpoint
    return attempts, steps, endpoint


if __name__ == "__main__":
    jobs, series, terminal = generate()
    save("attempts", "id K degree rate bits input status steps points polygon floor40 derivative", jobs)
    save("steps", "id step residual cap energy128 coefficients", series)
    save("endpoint", "id mode coefficient", terminal)
