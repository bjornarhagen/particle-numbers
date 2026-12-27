"""Sharp scale and endpoint-pair controls for study 227."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
W = 2**96


def save(name,keys,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(keys.split())
        w.writerows(rows)


def root(x,degree=2):
    j = isqrt(int(x*W**degree))
    if degree==4:
        j = isqrt(j)
    return F(j,W),F(j+1,W)


def endpoints():
    path = HERE/"half.csv"
    if not path.exists():
        path = HERE.parent/"225-halforder"/"bounds.csv"
    with path.open(newline="") as stream:
        table = {r["item"]:r for r in csv.DictReader(stream) if r["cutoff"]=="64"}
    a,b = F(table["cost_low"]["lower"]),F(table["cost_high"]["upper"])
    assert 0<a<=b
    return a,b


def costs(tests):
    a,b = endpoints()
    p,q = 1/(2*b*b),1/(2*a*a)
    tests["threshold"] = F(145,1000)<p<=q<F(212,1000)
    prev = F()
    for j in range(5):
        ratio = F(j,4)
        r,s = root(1-ratio)
        x,y = root(2/(1+s))[0],root(2/(1+r))[1]
        tests[f"factor_{j}"] = x>prev
        yield ratio,p,q,x,y,a*x,b*y,"limit" if j<4 else "necessary"
        prev = y
    # t=x², u=ℓ/ℓ★, so 4t(1−t)≥u. Omitting the 1/2 doubles the bound.
    t = F(1,2)
    cap = 4*t*(1-t)
    tests["parabola"] = cap==1 and cap<2
    tests["pair_vs_single"] = cap<F(3,2)<2*cap


def kernels(tests):
    for power in (2,3):
        sigma = F(power,4)
        kl = ku = pl = pu = F(1)
        prev = peak = F(0)
        descending = False
        for j in range(1,4097):
            x = F(16,16+j*j)**power
            a,b = root(x,4)
            kl,ku = kl+2*a,ku+2*b
            if j%2:
                pl,pu = pl-2*b,pu-2*a
            else:
                pl,pu = pl+2*a,pu+2*b
            # Compare fourth powers of j c_j to avoid rounding.
            y = j**4*x
            if y<prev:
                descending = True
            if descending:
                assert y<=prev
            peak = max(peak,y)
            prev = y
            if j not in (8,64,512,4096):
                continue
            assert kl+pl>0 and 0<peak<=4**4
            rl,ru = 2*kl/(ku+pu),2*ku/(kl+pl)
            tag = f"{power}_{j}"
            tests["off_"+tag] = -1<pl<=pu<1
            tests["ratio_"+tag] = F(9,5)<rl<=ru<F(11,5)
            tests["stress_"+tag] = ku<=11 if (power,j)==(3,8) else kl>11
            tests["variation_"+tag] = 2**4*peak<=8**4
            yield sigma,j,kl,ku,pl,pu,rl,ru,peak


def main():
    tests = {}
    save("costs","ratio star_lo star_hi factor_lo factor_hi cost_lo cost_hi status",costs(tests))
    save("kernels","sigma N zero_lo zero_hi anti_lo anti_hi ratio_lo ratio_hi peak_fourth",kernels(tests))
    save("controls","test passed",[(k,int(v)) for k,v in tests.items()])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
