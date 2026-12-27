"""Test single-digit phase steps on saved cloud trajectories."""
from collections import defaultdict
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import isqrt, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASES = range(2,37)
DIGITS = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"


def digits(n,b):
    if n<b:
        return DIGITS[n]
    return digits(n//b,b)+DIGITS[n%b]


def distance(turns):
    """Circular distance from zero in degrees, calculated before rounding."""
    return 360*abs(turns-round(turns))


def train(early):
    assert len(early)==37
    step=((early[-1]-early[0])/36)%1
    candidates={}
    for b in BASES:
        miss,k=min((distance(step-F(k,b)),k) for k in range(b))
        candidates[b]=(miss,k)
    best=min(BASES,key=lambda b:candidates[b][0])
    return step,candidates,best


def score(later,step):
    errors=[float(distance(t-later[0]-j*step)) for j,t in enumerate(later) if j]
    assert len(errors)==144
    return sqrt(sum(d*d for d in errors)/144)


def forecasts():
    peaks=defaultdict(list)
    with (HERE/"peaks.csv").open() as f:
        for r in csv.DictReader(f):
            if r["stride"]=="2" and r["window"]=="80":
                peaks[int(r["id"])].append(F(r["turns"]))
    with (HERE/"trials.csv").open() as f:
        trials={int(r["id"]):r for r in csv.DictReader(f)}
    for case in range(10):
        step,candidates,best=train(peaks[case][-181:-144])
        later=peaks[case][-145:]
        tr=trials[case]
        model=(F(tr["carrier"])/F(tr["sigma"]))%1
        raw,physical=score(later,step),score(later,model)
        for b,(fit,k) in candidates.items():
            rounded=F(k,b)
            q=rounded.denominator
            errors=[distance(later[j*q]-later[0]) for j in range(1,5)]
            yield (case,tr["w"],tr["h"],float(step),float(model),b,"0."+DIGITS[k],
                   rounded.numerator,q,int(b==best),float(fit),int(fit<=1),*map(float,errors),
                   int(max(errors)<=2),score(later,rounded),raw,physical)


def coverage():
    # Two half-arcs cover min(gap,2*tolerance) of each cyclic gap.
    for name,bases in [(b,[b]) for b in BASES]+[("all",BASES)]:
        values=sorted({F(k,b) for b in bases for k in range(b)})
        size=sum(bases)
        for angle in (F(1,10),F(1),F(2)):
            total=sum(min(v-u,angle/180) for u,v in zip(values,values[1:]+[F(1)]))
            yield (name,float(angle),size,len(values),size-len(values),
                   total.numerator,total.denominator,float(total))


def controls():
    with localcontext() as ctx:
        ctx.prec=50
        for b in BASES:
            label=digits(55,b)+"/"+digits(144,b)
            end=next((d for d in range(1,7) if b**d%144==0),None)
            exact=(Decimal(55)/144,(Decimal(3)-Decimal(5).sqrt())/2)
            for name,x in zip(("decimal_angle","golden"),exact):
                rational=name=="decimal_angle"
                expression=label if rational else (
                    f"({digits(3,b)}-sqrt({digits(5,b)}))/{digits(2,b)}")
                for d in range(1,7):
                    n=b**d
                    if rational:
                        lower,rest=divmod(n*55,144)
                        k=lower+int(2*rest>144)
                    else:
                        # floor((3n-sqrt(5n²)+1)/2) without floating point.
                        k=(3*n-isqrt(5*n*n))//2
                    value=F(k,n)
                    miss=distance(144*value)
                    shift=360*(value-F(55,144)) if rational else (Decimal(k)/n-x)*360
                    raw=distance(144*F(55,144)) if rational else (144*x-round(144*x))*360
                    yield (name,b,expression,end if rational else None,d,n,
                           "0."+digits(k,b).zfill(d),value.numerator,value.denominator,
                           float(shift),float(abs(raw)),float(miss))


def write(name,header,rows):
    with (HERE/name).open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__=="__main__":
    write("forecasts.csv","id w h step model base label numerator period selected fit_deg "
          "qualifies return1 return2 return3 return4 pass4 rms_digit rms_mean rms_model",forecasts())
    write("coverage.csv","base tolerance labels distinct duplicates numerator denominator fraction",coverage())
    write("controls.csv","input base exact finite_digits digits bins rounded numerator period "
          "change_deg original144 rounded144",controls())
