"""Audit the 13 exact gains. Use --replay for trajectories from launch."""
from fractions import Fraction as Q
import csv
import importlib.util
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
LOW = 1688
MID = Q(423503255033,549755813888)


def helper(name):
    file = HERE.parent/name/"check.py"
    alias = "check"+name[:3]
    if not file.exists():
        file = HERE/(alias+".py")
    spec = importlib.util.spec_from_file_location(alias,file)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lib,ref = helper("146-rebound"),helper("176-edge")
lib.HERE = lib.wave.HERE = HERE


def cases():
    yield "mid",MID
    for p in range(5,11):
        for letter,sign in (("m",-1),("p",1)):
            yield letter+str(p), MID+Q(sign,10**p)


# 146 calls its profile with an integer mask. Here each one-bit label
# selects a rational gain. The gain controls slot one in 176's launch.
GAINS = dict(cases())
ORDER = list(GAINS)


def initial(mask,bits):
    assert mask>0 and mask&(mask-1)==0
    q = GAINS[ORDER[mask.bit_length()-1]]
    ref.S = 2**bits
    def unpack(layer):
        x,y,_,_ = zip(*layer,strict=True)
        return list(x),list(y)
    return tuple(map(unpack,ref.initial(q)))


def bonds(text):
    out = {}
    for item in text.split():
        a,nums = item.split("=")
        p,n = map(int,nums.split(","))
        assert p+n and int(a) not in out
        out[int(a)] = p,n
    return out


def check_gains(w,events,details):
    archive = list(lib.table("sweep","182-saddle"))[65:]
    trials = {r["case"]:r for r in lib.table("trials")}
    eligible = {}
    for name,r,base in zip(ORDER,lib.table("comparison"),archive,strict=True):
        t = trials[name]
        assert r["case"]==name and GAINS[name]==Q(r["q"])==Q(base["q"])
        assert (base["role"],base["i"])==(
            ("middle","0") if name=="mid" else ("minus" if name[0]=="m" else "plus",name[1:]))
        assert int(r["W2921"])==w[name][2921]
        assert int(r["W6000"])==w[name][-1]
        last = int(t["last_tick"])
        assert last==int(r["last_event"])
        assert bonds(r["last_bonds"])=={j:v for (tick,j),v in events[name].items() if tick==last}
        seq = [int(base["W1688"])]*(6001-LOW)
        for token in base["changes"].split():
            tick,y = map(int,token.split("="))
            seq[tick-LOW:] = [y]*(6001-tick)
        misses = [i for i,a in enumerate(seq,LOW) if a!=w[name][i]]
        assert int(r["mismatches"])==len(misses)
        assert r["first_discrepancy"]==(str(misses[0]) if misses else "")
        total,error = Q(t["energy"]),Q(t["error"])
        assert Q(r["H_upper"])==total+error
        assert r["protected"]==t["certified"]=="1"
        eligible[name] = total+error<Q(11,20)
        assert int(r["below55"])==eligible[name]
        lo,hi = total-error-Q(base["H"]),total+error-Q(base["H"])
        tolerance = Q(1,1000)
        expect = "0" if lo>tolerance or hi<-tolerance else (
                 "1" if -tolerance<=lo<=hi<=tolerance else "")
        assert r["energy_match"]==expect
        if details:
            print(name,"discrepancies",misses,"W2921",w[name][2921],"W6000",w[name][-1],
                  "H upper",float(total+error),"energy comparison",expect)
    return eligible


def check_pairs(w,events,eligible,details):
    for k,r,base in zip(range(5,11),lib.table("pairs"),lib.table("controls","182-saddle"),strict=True):
        assert int(r["power"])==k==int(base["power"])
        left,right = "m"+str(k),"p"+str(k)
        x,y = w[left],w[right]
        first = ""
        prev,returns,start = x[LOW]==y[LOW],0,""
        for i in range(LOW,6001):
            same = x[i]==y[i]
            if not same:
                first = first or i
                if prev:
                    start = i
            elif not prev:
                returns += 1
                start = ""
            prev = same
        pattern = ""
        if start:
            pattern = int(x[start-1]==y[start-1]==-2 and
                          all((x[i],y[i])==(-2,-1) for i in range(start,6001)))
            cells = 0
            for key,name in (("minus_bonds",left),("plus_bonds",right)):
                active = {j:v for (tick,j),v in events[name].items() if tick==start}
                assert bonds(r[key])==active
                cells += sum(map(sum,active.values()))
            assert int(r["count"])==cells
        else:
            assert r["count"]==r["minus_bonds"]==r["plus_bonds"]==""
        assert [r[c] for c in ("first","returns","separation","pattern")]==list(map(str,(first,returns,start,pattern)))
        matched = (base["first"]==str(first) and base["returns"]==str(returns)
                   and base["pattern"]==str(pattern) and bool(start)
                   and abs(40*Q(base["separated"])-start)<Q(1,10**8))
        assert int(r["clock_match"])==matched
        width = None
        for a,b in ((left,right),(left,"mid"),("mid",right)):
            if eligible[a] and eligible[b] and (w[a][-1],w[b][-1])==(-2,-1):
                width = GAINS[b]-GAINS[a]
                assert 0<GAINS[a]<GAINS[b]<1
                for c in (a,b):
                    assert int(eligible[c]) and Q(11,20)+Q(1,100)<Q(3,4)
        assert r["narrow_width"]==(str(width) if width else "")
        if details:
            print("offset",k,"first",first,"returns",returns,"separation",start,
                  "pattern",pattern,"width",width,"clock comparison",matched)


def check(full,details):
    csv.field_size_limit(1_000_000)
    lib.shape.check_pi()
    lib.wave.profile = initial
    labels = {name:(27,(i,)) for i,name in enumerate(ORDER)}
    w,events = lib.trajectories("191",labels,full,details)
    if len(w)<len(labels):
        assert all(not list(lib.table(t)) for t in ("comparison","pairs"))
        print("191 incomplete",list(w))
        return
    eligible = check_gains(w,events,details)
    check_pairs(w,events,eligible,details)
    print("191 audited 13 gains","from launch" if full else "using stored bounds")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check("--replay" in sys.argv,"--details" in sys.argv)
