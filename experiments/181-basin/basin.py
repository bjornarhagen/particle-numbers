"""Check the constants of the two-boundary argument. Regenerate with python run.py 181."""
import csv
from fractions import Fraction as F
from pathlib import Path


HERE = Path(__file__).resolve().parent
L, H, D, GAMMA = 216, F(1, 16), F(1, 40), F(3, 50)
G, C = GAMMA*D/2, (D/H)**2
A = 1-C-D**2/2
J = F(".75")*F("1.04")
R, S, K = F(".93"), F(".108"), 4*F(22, 7)/L


def save(name, header, records):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(records)


def endpoints():
    for study, folder, mask in ((155, "155-stencil", "YM"), (142, "142-hidden", "127Y")):
        path = HERE/f"trials{study}.csv"
        if not path.is_file():
            path = HERE.parent/folder/"trials.csv"
        with path.open(newline="") as f:
            row, = [r for r in csv.DictReader(f) if r["case"]==mask]
        yield (int(study==142), study, mask, row["ticks"], row["winding"], row["H"],
               row["certified"], row["direct"], row["midpoint"])


def direct(cap):
    return F("1.04")*cap*(1+H*H/6)*(1+(C+D*D*9/2)/A)


def force(m):
    return (D**2*(m*m-1)-3+G)/(1+G)


def extremum(x):
    return x*x*(1-x)*(1-H*H*(1-x)/4)


def bounds():
    # 115 uses Lambda, drag, eta, xi with rounded-up S, D and M.
    step = F(".14")
    midpoint = F("2.85")
    lam = 4*(1-C)+D*D*(1-3*9)
    eta = 1-D*D*8/(2*A)
    xi = 1+D*D/(2*A)
    yield "kinetic", 0, A
    yield "damping", D*GAMMA, 2
    yield "step", 2*D*D*J/(A*H), step**2
    gap = midpoint**2-1-step**2/4
    yield "square", 0, gap
    yield "midpoint", 4*J/H, gap**2
    yield "layers", midpoint+step/2, 3
    yield "pair", 0, lam
    yield "drag", 8*D*midpoint*step/lam**2, GAMMA
    yield "positive", 0, eta
    yield "induction", xi, F("1.04")*eta
    yield "spatial", direct(F(".75")), F(".932")
    yield "small", F(".932"), L*(1-R**2)**2/4
    root = F("1.414")
    primitive = R-R**3/3
    yield "radical", root**2, 2
    yield "travel", F(".932"), root*primitive
    yield "limit", (1+H**2/6)*J, root*(primitive-S)

    # 125 uses a lower bound on the radius and the mean of the static stress.
    U = F(1, 8)
    yield "acute", H*K, root*S*S
    yield "cutoff", K*K, extremum(U)
    yield "gradient", 2*H*J, F(".313")**2
    D0 = J/L+H*J*F(".313")/2
    yield "stationary", D0+K*K/(2*S*S)+H*H*K**4/(2*S**6), (1-U)**2/4
    yield "frequency", K, 1
    yield "coercivity", 2*K*K, (1-K*K)*(1-H*H*K*K/2)
    yield "end", L*K*K/2, F(".37")

    # Fixed pulse. 0 <= q*f <= 1. Use |q*f - mu| <= 1 in both bounds.
    values = []
    for j in range(128):
        u = F(min(2*j+1, 255-2*j), 128)
        values.append(u**3*(10-15*u+6*u*u))
    mu = sum(values)*F(2, 9*128)
    var = sum(z*z for z in values)*F(2, 9*128)-mu*mu
    p = (D*(1+G)*F(11, 5))**2/var
    yield "minimum", 0, min(values)
    yield "maximum", max(values), 1
    yield "mean_low", 0, mu
    yield "mean_high", mu, 1
    yield "launch", p, 1
    yield "older", 1+p, 4

    m = F("80.5")
    k = 2-2*C+D*D
    yield "diagonal", k, D**2*m**2
    yield "escape", F("1.04"), force(m)
    r = 81
    speed = (max(k, 3*D**2*r**2-k)+2*C+1-G)/(1+G)
    yield "state", max(1, speed), 12
    energy = L*(4*r/D**2+4*r/H**2+r*(1+r*r))
    yield "energy", energy, 2**28


def clocks():
    for n in (0, 1, 10, 100, 1000, 10000):
        delta = 21640+4*n
        test = 100*2**28*12**(6000+n)
        weak = delta-n
        yield n, delta, test.bit_length(), int(test<2**delta), weak, int(test<2**weak)


def controls():
    yield "larger_checkpoint", direct(F(".76")), F(".932")
    yield "smaller_escape", 1, force(80)
    yield "first_test", K**2, extremum(S*S)
    yield "clock_ratio", 12, 2**3


def checks(rows):
    for name, a, b in rows:
        yield name, a, b, b-a, int(a<b)


if __name__=="__main__":
    save("endpoints", "gain study case ticks winding H certified direct midpoint", endpoints())
    save("bounds", "test left right slack passes", checks(bounds()))
    save("clocks", "n exponent bits passes weaker weaker_passes", clocks())
    save("controls", "test left right slack passes", checks(controls()))
