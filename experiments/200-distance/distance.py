"""Retain the weighted-energy square in reflected event comparisons. Run python run.py 200."""
from collections import Counter,defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCES = {124:"124-triples",139:"139-contact",148:"148-mixed",184:"184-longer"}
H,D,G = F(1,16),F(1,40),F(3,50)
B = 133
methods = ("prior","rounded","square","damped")


@lru_cache(None)
def load(tag,n):
    path = HERE/f"{tag}{n}.csv"
    if not path.is_file():
        path = HERE.parent/SOURCES[n]/(tag+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(tag,header,rows):
    with (HERE/(tag+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def factors():
    lam,chi,eta = 129,F(5,4),12
    assert lam==1+2*(chi-1)/H**2 and eta==F(3,2)/(2*H)
    p = lam*(1-D**2*lam/4)
    w = F(eta**2*lam,lam-12)
    assert p>0 and 1-D**2*lam/2-D**2*chi/H**2>=0 and 4*lam>48
    def valid(b):
        return b*p>=lam*lam and b*chi*(1-D**2*lam/2)>=w and w*H**2>=b*D**2*chi**2
    assert valid(B) and not valid(B-1)
    pulses = [F(2*min(j,127-j)+1,128) for j in range(128)]
    f = [x**3*(10-15*x+6*x*x) for x in pulses]
    variance = sum(x*x for x in f)/576-(sum(f)/576)**2
    gain2 = F(11,5)**2/variance
    prefactor = gain2*(1+D*G/2)**2/p
    assert prefactor*F(4,3)<1
    return prefactor*sum(x*x/4**j for j,x in enumerate(f))/(1-F(1,4**128))


def rho(label):
    if label=="prior":
        return F(289,1000)
    def reaches(value):
        if label=="rounded":
            return value**2>=D**2*B
        if label=="square":
            return value**2*(1+D**2*B)>=D**2*B
        assert label=="damped"
        return (2*D*B-G*value)**2 <= value**2*(4*B+G**2)*(1+D**2*B)
    low,high = 0,10**7
    while high-low>1:
        mid = (high+low)//2
        if reaches(F(mid,10**7)):
            high = mid
        else:
            low = mid
    return F(high,10**7)


@lru_cache(None)
def required(t,R,pref2):
    # 2 U R^(t/2) < 2^(D-41). Compare integers after squaring.
    left = (pref2.numerator*R.numerator**t)<<84
    right = pref2.denominator*R.denominator**t
    i = max(0,(left.bit_length()-right.bit_length())//2)
    return i+int(left>=(right<<(2*i)))


def read_events(n):
    active = defaultdict(Counter)
    for r in load("patches",n):
        assert not int(r["unresolved"])
        for key,sign in (("positive",1),("negative",-1)):
            if int(r[key]):
                active[r["case"]][int(r["tick"]),int(r["site"]),sign] += int(r[key])
    return active


def compare():
    refs = {n:read_events(n) for n in SOURCES}
    for g in range(13,19):
        width = 128*g
        for label in ("++","+-","-+"):
            n = (139 if g<15 else 184) if label=="++" else 148
            case = ("g" if n!=148 else "r")+str(g)
            trial, = [r for r in load("trials",n) if r["case"]==case]
            assert int(trial["peak_cap"])<=16*65536 and int(trial["safe_bits"])>=80
            length = width*(2 if n==148 else 1)
            start = 447+width*(label=="-+")
            actual = Counter()
            for (t,j,z),v in refs[n][case].items():
                r = (j-start)%length
                if r<=width:
                    actual[t,r,z] += v
                    if length==width and not r:
                        actual[t,width,z] += v
            baseline = Counter()
            for i,c in enumerate(label):
                for (t,j,z),v in refs[124]["026"].items():
                    r = (j-447+1728)%3456-1728
                    if c=="-":
                        r,z = -r,-z
                    assert abs(r)<width//2
                    if 0<=r+i*width<=width:
                        baseline[t,r+i*width,z] += v
            assert baseline<=actual
            extra = actual-baseline
            lost = unsafe = 0
            for (t,r,z),v in sorted(extra.items()):
                avail = min(r,width-r)-192
                target = width-r
                assert not any(baseline[t,target,s] for s in (1,-1))
                other = extra[t,target,-z]
                lost += max(0,v-other)
                unsafe += v*int(avail<required(t,F(1289,711),F(1)))
                yield g,label,t,r,z,v,other,avail
            prior = [r for r in load("contacts",184) if int(r["g"])==g and r["word"][1:3]==label]
            assert len(prior)==4
            for row in prior:
                assert [int(row[k]) for k in ("extra","unpaired","unsafe","contaminated")]==[
                    extra.total(),lost,unsafe,0]


def run():
    pulse = factors()
    rates,distances,results = [],[],[]
    original = list(compare())
    for name in methods:
        step = rho(name)
        rate = (1+step)/(1-step)
        for kind,pref in (("unit",F(1)),("pulse",pulse)):
            rates.append((name,kind,step,rate,pref))
            for tick in (2100,6000):
                dist = required(tick,rate,pref)
                width = (dist+448+63)//64
                distances.append((name,kind,tick,dist,width))
            for row in original:
                dist = required(row[2],rate,pref)
                results.append((name,kind,*row,dist,row[-1]-dist,int(row[-1]>=dist)))
    save("rates","method profile rho rate U2",rates)
    save("widths","method profile tick distance spacing",distances)
    save("events","method profile g signs tick r sign count reflected available required clearance pass",results)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
