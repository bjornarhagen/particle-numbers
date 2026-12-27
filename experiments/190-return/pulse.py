"""Locate winding changes and compare local arrival clocks. Run python run.py 190."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
N, FIRST, STOP = 3456, 1688, 6000
D, G, R = 1/40, 3/4000, (16/40)**2
Q0 = F(423503255033,549755813888)
SITES = np.arange(-96,97)
LEVELS = (.002,.005,.01)
SLIPS = "power stage tick side change events unresolved valid"
OFFSETS = ("power source_site fraction50 fraction_final first returns last "
           "mismatch_minus mismatch_plus arrival_b arrival_185")
SHAPES = "time sign center_offset k gap profile_error cosine phase_cosine"
CLOCKS = ("power threshold label x distance direction measured derivative eligible "
          "travel flat separation stencil uncorrected from32 from122")


def rows(name):
    path = HERE/(name+"182.csv")
    if not path.exists():
        path = HERE.parent/"182-saddle"/(name+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name,header,table):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(header.split())
        for row in table:
            assert len(row)==len(header.split())
            writer.writerow(row)


def det(a,b):
    return (a.conjugate()*b).imag


def sign_quad(points):
    # Strict separation or convex orientation in (time, space) order.
    axes = list(points)
    axes.extend(1j*(a-b) for a,b in combinations(points,2))
    for d in axes:
        projections = [(d.conjugate()*x).real for x in points]
        if min(projections)>1e-11*abs(d) or max(projections)<-1e-11*abs(d):
            return 0
    edges = [points[i]-points[i-1] for i in range(4)]
    areas = [det(v[i-1],v[i]) for v in (points,edges) for i in range(4)]
    if min(areas)>1e-13:
        return 1
    if max(areas)<-1e-13:
        return -1
    return None


def cells(old,u):
    data = np.array([old,u,np.roll(u,-1),np.roll(old,-1)])
    possible = np.ones(N,dtype=bool)
    for z in data.real,data.imag:
        possible &= (z.min(0)<=1e-11)&(z.max(0)>=-1e-11)
    active,bad = {},[]
    for j in np.flatnonzero(possible):
        label = sign_quad(data[:,j])
        if label is None:
            bad.append(j)
        elif label:
            active[j] = label
    return active,bad


def simulate(q,watch):
    central = q==Q0
    site = 1-abs((np.arange(128)+.5)/64-1)
    pulse = site**3*(10+site*(6*site-15))
    mu = 2*pulse.mean()/9
    scale = 2.2*D*(1+G)/sqrt(2*(pulse*pulse).mean()/9-mu*mu)
    marks = np.zeros(27)
    marks[[0,9,16,17,19]] = 1
    marks[1] = float(q)
    old = 1-1j*scale*(np.kron(marks,pulse)-mu)
    u = np.ones_like(old)
    fields = np.zeros((601,N),complex)
    if central:
        w = np.zeros_like(old)
        z = w.copy()
        w[128:256] = -1j*scale*pulse
        tangent = np.empty_like(fields)
    curve = []
    probes = {}
    for tick in range(STOP+1):
        if tick%10==0:
            fields[tick//10] = u
            if central:
                tangent[tick//10] = z
        if tick in watch:
            probes[tick] = z.copy() if central else cells(old,u)
        if not central and tick>=FIRST:
            turns = np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi)
            assert abs(turns-round(turns))<1e-7
            curve.append(round(turns))
        if tick==STOP:
            break
        diagonal = 2-2*R+D*D*(1-abs(u)**2)
        if central:
            change = -2*u*(u.conj()*z).real
            next_z = (diagonal*z+R*(np.roll(z,1)+np.roll(z,-1))-(1-G)*w+D*D*change)/(1+G)
            w,z = z,next_z
        old,u = u,(diagonal*u+R*(np.roll(u,1)+np.roll(u,-1))-(1-G)*old)/(1+G)
    assert np.isfinite(fields).all()
    return fields,(tangent if central else np.asarray(curve)),probes


def sample(center):
    return (center+SITES)%N


def fraction(z,center):
    energy = abs(z)**2
    return energy[sample(center)].sum()/energy.sum()


def fit(u,z,sign):
    s = abs(u)**2
    i = np.argmin(s[32:161])+32
    if i==32 or i==160:
        return None
    a,b,c = s[i-1:i+2]
    curvature = a-2*b+c
    if curvature<=0:
        return None
    d = (a-c)/(2*curvature)
    power = b-curvature*d*d/2
    if not 0<power<2/3:
        return None
    val = u[i]*(1-abs(d))+u[i+int(np.sign(d))]*abs(d)
    offset = (i+d-96)/16
    x = SITES/16-offset
    k = sign*sqrt(power/2)
    phase = np.exp(1j*(np.angle(val)+sign*pi/2+k*x))
    root = sqrt(1-3*k*k)
    profile = np.tanh(root*x/sqrt(2))
    field = phase*(root*profile-1j*sqrt(2)*k)
    lam = (sqrt((1+k*k)**2+3*root**4)-1-k*k)/2
    mode = phase*(3*sqrt(2)*k*root*profile/(lam+1.5*root**2)+1j)/np.cosh(root*x/sqrt(2))
    norm = np.linalg.norm
    def cosine(v):
        return abs(np.vdot(v,z).real)/(norm(v)*norm(z))
    return (offset,k,abs(abs(k)-.044213128933962),norm(field-u)/norm(u),
            cosine(mode),cosine(1j*field))


def profiles(u,z,source):
    ids = sample(source)
    for i in range(185,249):
        for sign in (-1,1):
            values = fit(u[i,ids],z[i,ids],sign)
            yield (i/4,sign,*(values or [""]*6))


def expected(row):
    w = np.full(6001-FIRST,int(row["W1688"]))
    for part in row["changes"].split():
        start,value = map(int,part.split("="))
        w[start-FIRST:] = value
    return w


def crossing(signal,threshold):
    indices = np.flatnonzero(signal>=threshold)
    if not len(indices):
        return None
    i = indices[0]
    a,b = signal[i-1:i+1]
    return (i-1+(threshold-a)/(b-a))/4


def distance(x,y):
    return min(abs(x-y),216-abs(x-y))


def timing(p,source,last,gap,z):
    sites = [("source",source),("old",2960)]+[(str(i),64+128*i) for i in range(27)]
    launch = {}
    for label,j in sites:
        x = j/16
        d = distance(x,source/16)
        direction = 1 if (j-source)%N<=N//2 else -1
        ids = sample(j)
        observed = np.sqrt(np.mean(abs(gap[:,ids])**2,axis=1))/2
        predicted = np.sqrt(np.mean(abs(z[:,ids])**2,axis=1))*10**(-p)
        for threshold in LEVELS:
            t = crossing(observed,threshold)
            point = crossing(predicted,threshold)
            if label=="source":
                launch[threshold] = t
            T = launch[threshold]
            forecasts = [None]*7
            eligible = 0
            if T is not None:
                delay = max(0,d-6)
                eligible = int(label.isdigit() and 16<=d<=72 and T+delay<=145)
                forecasts = [T+delay,T,last+delay,T+delay/2.5,T+d,
                             T+max(0,distance(x,32)-6),T+max(0,distance(x,122)-6)]
            yield p,threshold,label,x,d,direction,t,point,eligible,*forecasts


def events(p,stage,tick,sign,curve,probes):
    active,bad = probes[tick]
    change = curve[tick-FIRST]-curve[tick-FIRST-1]
    found = " ".join(f"{j}={item}" for j,item in active.items())
    uncertain = " ".join(map(str,bad))
    return p,stage,tick,sign,change,found,uncertain,int(not bad and sum(active.values())==change)


def run():
    archived = rows("sweep")[66:]
    controls = rows("controls")
    watch = [round(float(c["separated"])*40) for c in controls]
    field,z,probes = simulate(Q0,watch)
    source = int(np.argmax(abs(z[200])))
    area = fraction(z[200],source)
    save("shapes",SHAPES,profiles(field,z,source))
    del field
    slips,offsets,clocks = [],[],[]
    for p,c,t in zip(range(5,11),controls,watch,strict=True):
        first = int(c["first"])
        delta = F(1,10**p)
        u,a,left = simulate(Q0-delta,(first,t))
        v,b,right = simulate(Q0+delta,(first,t))
        choices = slice(2*(p-5),2*(p-5)+2)
        x,y = archived[choices]
        assert F(x["q"])==Q0-delta and F(y["q"])==Q0+delta
        mis = np.count_nonzero(a!=expected(x)),np.count_nonzero(b!=expected(y))
        for stage,tick in (("first",first),("final",t)):
            slips.append(events(p,stage,tick,"minus",a,left))
            slips.append(events(p,stage,tick,"plus",b,right))
        same = a==b
        start = FIRST+np.flatnonzero(~same)[0]
        end = FIRST+np.flatnonzero(same)[-1]+1
        returns = np.count_nonzero(same[1:] & ~same[:-1])
        times = list(timing(p,source,t/40,u-v,z))
        clocks.extend(times)
        offsets.append((p,source,area,fraction(probes[t],source),start,returns,end,
                        *mis,times[1][6],times[4][6]))
        del u,v
    save("clocks",CLOCKS,clocks)
    save("offsets",OFFSETS,offsets)
    save("slips",SLIPS,slips)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
