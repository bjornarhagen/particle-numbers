"""231. Compare opposite phase imprints and finite free propagation."""
from cmath import exp
import csv
from fractions import Fraction as Q
from math import pi, sin, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
# z^m times factors a + (b+ic) z^d
WAVES = {
    "left": (-7, []), "rest": (0, []), "right": (11, []),
    "swap1": (-1, [(2,2,1,0)]), "swap2": (-1, [(2,1,2,0)]),
    "A": (-3, [(2,2,1,0),(4,3,1,0)]),
    "B": (-3, [(2,2,1,0),(4,1,3,0)]),
    "C": (-6, [(2,3,1,1),(5,1,-2,0)]),
    "node": (0, [(1,1,-1,0)]),
}


# Laurent polynomials, with (k,t) denoting z^k i^t.
def poly(terms):
    p = {}
    for k,t,a in terms:
        key = k,t%2
        p[key] = p.get(key,0) + (a if t%4<2 else -a)
    return {key:a for key,a in p.items() if a}


def add(*args):
    return poly((k,t,a) for p in args for (k,t),a in p.items())


def scale(p,b,t=0):
    return poly((k,s+t,a*b) for (k,s),a in p.items())


def mul(p,q):
    return poly((k+l,s+t,a*b) for (k,s),a in p.items() for (l,t),b in q.items())


def star(p):
    return poly((-k,-t,a) for (k,t),a in p.items())


def norm(p):
    return mul(p,star(p))


def diff(p):
    return poly((k,t+1,k*a) for (k,t),a in p.items())


def second(p):
    return diff(diff(p))


def twice_imag(p):
    return add(scale(p,1,-1),scale(star(p),1,1))


def wave(m,factors):
    u = {(m,0):1}
    w = m
    current = poly([(0,0,2*m)])
    for d,a,b,c in factors:
        v = poly([(d,0,b),(d,1,c)])
        f = add({(0,0):a},v)
        # Twice the phase slope of f times |f|².
        slope = scale(add(scale(norm(v),2),scale(add(v,star(v)),a)),d)
        current = add(mul(current,norm(f)),mul(norm(u),slope))
        u = mul(u,f)
        if w is not None:
            size = b*b+c*c-a*a
            w = None if size==0 else w+d*(size>0)
    assert current==twice_imag(mul(star(u),diff(u)))
    return u,current,w


COS2 = {(1,0):1,(-1,0):1}  # 2 cos θ


def arm(u,j,sign,trap):
    rho = norm(u)
    potential = {}  # 4U
    if trap=="common":
        potential = add({(1,1):-4,(-1,1):4,(3,0):4,(-3,0):4},scale(rho,12))
    if trap=="offset":
        potential = scale(COS2,8*sign)

    def grad(v):
        return add(scale(diff(v),2),scale(mul(COS2,v),sign,1))

    def h(v):
        return add(scale(grad(grad(v)),-1),mul(potential,v))

    # h represents 4H. Return both derivatives multiplied by 16N.
    hu = h(u)
    prod = mul(star(u),h(hu))
    first = scale(twice_imag(mul(star(u),hu)),4)
    accel = add(scale(norm(hu),2),scale(add(prod,star(prod)),-1))
    assert first==scale(diff(add(j,scale(mul(COS2,rho),sign))),-16)
    kinetic = scale(second(add(norm(grad(u)),scale(second(rho),-1))),16)
    assert accel==add(kinetic,scale(diff(mul(rho,diff(potential))),8))
    return first,accel


def observe(parts,trap):
    for sign in (1,-1):
        arms = [arm(u,j,sign,trap) for u,j,w in parts]
        yield from (add(*terms) for terms in zip(*arms))


def coeff(p,k,n):
    return tuple(Q(p.get((k,t),0),n) for t in (0,1))


def responses():
    for name in [*WAVES,"mixture","mismatch"]:
        if name=="mixture":
            parts = [wave(-1,[]),wave(1,[])]
        elif name=="mismatch":
            parts = [wave(0,[])]
        else:
            parts = [wave(*WAVES[name])]
        n = 16*sum(norm(u)[0,0] for u,j,w in parts)
        true = scale(add(*(j for u,j,w in parts)),8)
        winding = parts[0][2] if len(parts)==1 else None
        for trap in (["offset"] if name=="mismatch" else ["free","common"]):
            sp,ap,sm,am = obs = tuple(observe(parts,trap))
            if name=="mixture":
                assert obs==tuple(scale(v,2) for v in observe([wave(0,[])],trap))
            if name=="mismatch":
                assert obs==tuple(observe([wave(1,[])],"free"))
            f = scale(add(sp,sm),Q(1,2))
            d = add(ap,scale(am,-1))
            nonzero = poly((k,t+1,Q(a,2*k)) for (k,t),a in f.items() if k)
            mu,imag = (x-y for x,y in zip(coeff(d,1,-8),coeff(nonzero,2,1)))
            assert imag==0
            recovered = add(nonzero,{(0,0):mu})
            assert recovered==({(0,0):n} if name=="mismatch" else true)
            assert f==scale(diff(recovered),-2)
            assert d==scale(second(mul(COS2,recovered)),8)
            powers = [coeff(norm(a),0,n*n)[0] for a in (ap,am)]
            yield (name,trap,*coeff(f,2,n),*coeff(d,1,n),coeff(true,0,n)[0],
                   mu/n,"" if winding is None else winding,*powers)


def solve(a,b):
    """Solve for the P products by pivoted elimination."""
    rows = [[z**l for z in a]+[y] for l,y in enumerate(b)]
    for j in range(len(a)):
        k = max(range(j,len(a)),key=lambda k:abs(rows[k][j]))
        rows[j],rows[k] = rows[k],rows[j]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for k,r in enumerate(rows):
            if k!=j:
                rows[k] = [x-r[j]*y for x,y in zip(r,rows[j])]
    return [r[-1] for r in rows]


def sample(name,x):
    u = wave(*WAVES[name])[0]
    return sum(a*1j**t*exp(1j*k*x) for (k,t),a in u.items())/sqrt(norm(u)[0,0])


def trial(p,u):
    tau = pi/p
    indices = range(p)
    w = [exp(2j*r*tau) for r in indices]
    c = [exp(1j*r*(p-r)*tau) for r in indices]
    shifts = [sin((2*j+0.5)*tau) for j in indices]
    a = [exp(1j*(shifts[j]-shifts[(j+1)%p])) for j in indices]
    x = [u[j]*u[(j+1)%p].conjugate()*w[-j]/p for j in indices]
    data,signals = [],[]
    for l in indices:
        f = [u[j]*exp(1j*l*shifts[j]) for j in indices]
        v = [sum(f[j]*w[-r*j%p] for j in indices)/p for r in indices]
        y = [abs(sum(c[r]*v[r]*w[r*j%p] for r in indices))**2 for j in indices]
        signals.append(-exp(1j*tau)*sum(y[j]*w[-j] for j in indices)/p)
        data.extend(y)
    good = all(abs(h-sum(x[j]*a[j]**l for j in indices))<1e-11
               for l,h in enumerate(signals))
    inverse = p>8 or all(abs(t-s)<1e-6 for t,s in zip(solve(a,signals),x))
    return data,good,inverse


def clocks():
    for p in (*range(2,9),16):
        def rank(offset):
            angles = [(offset+4*j+2)%(4*p) for j in range(p)]
            return len({min(k,4*p-k) for k in angles})
        for h in (4,8,16,56,112):
            phases = {((m+h)**2-m*m)%(2*p) for m in range(2*p)}
            assert (len(phases)==1)==(h%p==0)
            if h%p==0:
                assert phases=={(p*h)%(2*p)}
        angles = [(2*j+0.5)*pi/p for j in range(p)]
        a,b,c = [[sample(name,t) for t in angles] for name in "ABC"]
        states = [a,b,c]
        for h in (8,16,56,112):
            z = [exp(1j*h*t) for t in angles]
            states.append([v*(1-2*q)/(2-q) for v,q in zip(a,z)])
        trials = [trial(p,u) for u in states]
        data = [row[0] for row in trials]
        diffs = [[abs(t-s) for t,s in zip(data[0],data[k])] for k in (1,3,4,5,6)]
        peaks = list(map(max,diffs))
        ok = all(d<1e-11 if h%p==0 else d>1e-6
                 for d,h in zip(peaks,(4,8,16,56,112)))
        raw = [max(d[:p]) for d in diffs[:2]]
        ok &= (p!=8 or raw[0]<1e-11) and (p!=16 or raw[1]<1e-11)
        yield (p,rank(1),rank(0),int(all(t[1] for t in trials)),
               int(all(t[2] for t in trials)) if p<=8 else "",int(ok),
               *(f"{v:.6f}" for v in [*peaks,*raw]))


def save(name,fields,rows):
    with (HERE/(name+".csv")).open("w",newline="") as file:
        writer = csv.writer(file,lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("response","state trap F2r F2i D1r D1i true_mu inferred_mu W power_plus power_minus",
         responses())
    save("clocks","P rank rank_zero forward inverse peaks B h8 h16 h56 h112 raw_B raw_h8",
         clocks())
