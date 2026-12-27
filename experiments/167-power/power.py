"""Certified quadrature launch at the power spectrum of 156. Use python run.py 167."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
YUNIT = 1 << 128
UNIT = 10**15
LADDER = ((32,10,8,48),(128,16,16,80))


def source():
    path = HERE/"attempts156.csv"
    if not path.is_file():
        path = HERE.parent/"156-persist"/"attempts.csv"
    with path.open() as file:
        passed = {r["input"]:F(int(r["step"]),int(r["rate"])) for r in
                  csv.DictReader(file) if r["status"]=="permanent"}
    assert passed["exact"]==passed["32"]==13


def write(name,fields,rows):
    with (HERE/(name+".csv")).open("w",newline="") as file:
        out = csv.writer(file,lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


def rt(n):
    return isqrt(n-1)+1 if n else 0


def launch(k,rate,S):
    real = [S*int(j==0) for j in range(-k,k+1)]
    gain = [({1:2,2:-1}.get(abs(j),0)*S)//(2*rate) for j in range(-k,k+1)]
    return [(real,[0]*len(real)),([0]*len(real),gain)]


def join(rows):
    field,slope = [],[]
    for coord in zip(*rows):
        field.append(list(map(sum,zip(*coord))))
        slope.append([sum(i*x for i,x in enumerate(series)) for series in zip(*coord)])
    return [tuple(field),tuple(slope)]


def expansion(k,p,H,S,start):
    # Each coordinate of |u|^2 u has at most two real triple products
    # with at most N^2 terms per coefficient per product.
    cap = 16*S
    N = (p+1)*(2*k+1)
    limit = 2*N**2*cap**3
    width = (limit.bit_length()+8)//8
    half = 1 << (8*width-1)
    assert half>limit
    bias = {d:int.from_bytes(half.to_bytes(width,"little")*d,"little") for d in (4*k+1,6*k+1)}

    def unpack(product,d):
        buf = (product+bias[d]).to_bytes(width*d,"little")
        return [int.from_bytes(buf[i:i+width],"little")-half for i in range(0,len(buf),width)]

    rows = []
    a,b = [],[]
    def append(row):
        rows.append(row)
        for parts,output in zip(row,(a,b),strict=True):
            assert len(parts)==2*k+1 and parts==parts[::-1] and max(map(abs,parts))<=cap
            output.append(sum(z << (8*width*i) for i,z in enumerate(parts)))

    append(start[0])
    append(start[1])
    M = lcm(*range(1,3*p+2))
    upper = integral = 0
    squared = []
    for j in range(3*p+1):
        if j<=2*p:
            # By spatial evenness these are real coefficients of A²+B².
            value = 2*sum(a[w]*a[j-w]+b[w]*b[j-w] for w in range(max(0,j-p),(j+1)//2))
            if j%2==0:
                value += a[j//2]**2+b[j//2]**2
            squared.append(value)
            u = unpack(value,4*k+1)
            if j==0:
                constant = u[2*k]
            upper += sum(map(abs,u))

        terms = range(max(0,j-2*p),min(p,j)+1)
        den = 16*H**2*(j+1)*(j+2)*S**2
        norm = 0
        coeff = []
        for c,field in enumerate((a,b)):
            cube = sum(field[w]*squared[j-w] for w in terms)
            R = [16*x for x in unpack(cube,6*k+1)]
            if j<=p:
                new = []
                for index,m in enumerate(range(-k,k+1)):
                    i = index+2*k
                    value = (m*m-16)*rows[j][c][index]
                    if j<p:
                        value += 8*H*(j+1)*rows[j+1][c][index]
                    R[i] += S**2*value
                    if j+2<=p:
                        x = (den//2-R[i])//den
                        new.append(x)
                        R[i] += den*x
                coeff.append(new)
            norm += sum(x*x for x in R)
        if j+2<=p:
            append(tuple(coeff))
        integral += rt(norm)*(M//(j+1))
    return join(rows),(upper,max(0,2*constant-upper),integral)


def advance(y,bound,p,H,S):
    U,V,I = bound
    if U>36*S*S:
        return "amplitude",None
    # Bound of 156. Here lambda is in units of (192 S²)^−1.
    lam = max(0,165*S*S-64*V,192*U-257*S*S)
    den = 1536*H*S*S
    if lam>=den:
        return "growth",None
    D = 16*S**3*H*lcm(*range(1,3*p+2))
    y = -(-((y*D+YUNIT*I)*(den+lam)**4)//(D*(den-lam)**4))
    return ("error" if 4096*y>=YUNIT else "ok"),y


def terminal(endpoint,k,H,S):
    (a,b),(da,db) = endpoint
    kinetic = 16*H**2*sum(x*x for v in (da,db) for x in v)
    spatial = sum((j*x)**2 for v in (a,b) for j,x in enumerate(v,-k))
    potential = 0
    for lag in range(2*k+1):
        c = sum(x*y for u in (a,b) for x,y in zip(u,u[lag:]))
        potential += 2*c*c if lag else (S*S-c)**2
    J = S*S*(kinetic+spatial)+8*potential
    root80 = (rt(J << 160)+4*S*S-1)//(4*S*S)
    energy = F(88,7)*(F(root80,2**80)+F(6,4096))**2
    return J,root80,energy,int(energy<F(".939"))


def solve():
    attempts,steps,targets = [],[],[]
    for case,settings in enumerate(LADDER,1):
        K,p,H,b = settings
        S = 1 << b
        prefix = case,*settings
        endpoint = launch(K,H,S)
        history = []
        y = 0
        for i in range(1,24*H+1):
            endpoint,bound = expansion(K,p,H,S,endpoint)
            history.append(bound)
            label,y = advance(y,bound,p,H,S)
            steps.append((case,i,*bound,y))
            if label!="ok":
                attempts.append((*prefix,"exact",i,label,y))
                print("167 trial",case,"stopped",i,label,flush=True)
                break
            if i%H==0 and i>=8*H:
                target = terminal(endpoint,K,H,S)
                targets.append((case,i,*target))
                print("167 trial",case,"time",i//H,"energy bound",float(target[2]),flush=True)
                if target[-1]:
                    attempts.append((*prefix,"exact",i,"permanent",y))
                    for j in range(16,81,8):
                        y = YUNIT >> j
                        for t,bound in enumerate(history,1):
                            label,y = advance(y,bound,p,H,S)
                            if label!="ok":
                                break
                        else:
                            label = "permanent"
                        attempts.append((*prefix,j,t,label,y))
                    return attempts,steps,targets
        else:
            attempts.append((*prefix,"exact",24*H,"endpoint",y))
    return attempts,steps,targets


def exponential(x):
    term = total = F(1)
    for j in range(1,41):
        term *= x/j
        total += term
    end = total+term*x/41/(1-x/42)
    return floor(total*UNIT),ceil(end*UNIT)


def clocks():
    u,v = exponential(F("2.6"))
    for slope in (88,89):
        a,b = exponential(F("2.6")*slope/100)
        for n in (1,2,4,8,16,32,64,128,256,512):
            start = F(44*UNIT,2**80)
            lo = floor(start*F(u,UNIT)**18*F(a,10*UNIT)**n)
            hi = ceil(start*F(v,UNIT)**18*F(b,10*UNIT)**n)
            gap = 89*UNIT//1000
            label = "pass" if hi<gap else "short" if lo>=gap else "unclear"
            yield n,slope,F(1800+n*slope,100),u,v,a,b,lo,hi,label


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source()
    attempts,steps,targets = solve()
    write("attempts","id K degree rate bits input step status Y128",attempts)
    write("steps","id step upper lower integral Y128",steps)
    write("targets","id step J root80 energy_upper passes",targets)
    write("clocks","n slope100 time base_lo base_hi factor_lo factor_hi loss_lo loss_hi status",clocks())
