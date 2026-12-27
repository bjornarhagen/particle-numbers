"""Bounds at and above Sobolev order one half. Run python run.py 198."""
import csv
from fractions import Fraction as F
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        out = csv.writer(f,lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


def caps():
    for j in range(1,13):
        sigma = F(1,2)+F(1,2**j)
        factor = 1+32*(1+1/(2*sigma-1))
        bound = factor/128**2
        yield j,sigma,factor,bound,int(bound<F(2,5)**2)


def derivative(poly):
    return [i*a for i,a in enumerate(poly) if i]


def square_mass(poly):
    return sum(F(a*b,i+j+1) for i,a in enumerate(poly) for j,b in enumerate(poly))


def costs():
    d = derivative([0,0,3,-2])
    a,b = square_mass(d),square_mass(derivative(d))
    assert a==F(6,5) and b==12 and d[0]==sum(d)==0
    for j in (*range(1,21),32,64,128):
        goal = F(1,4*2**j)**2
        for label,k in (("main",4**j),("half",4**j//2),("fixed",3)):
            if k<3:
                continue
            upper = F(407,1000)**2*(a+b/k**2)/(4*k)
            yield j,label,k,a,b,upper,goal,int(upper<goal)


def controls():
    poly = [0,1,0,-2,0,1]
    a,b = 2*square_mass(poly),2*square_mass(derivative(poly))
    # Squared lower bound for the critical seminorm squared.
    length = 8*F(22,7)
    test = (2*b/length)**2*b/a
    for j in (1,4,8,16,32):
        width = F(1,2**j)
        rms2 = 2*width*b
        yield j,width,a,b,rms2/length,rms2/24,test,int(test>F(1,5)**2)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("cap","j sigma coefficient sup_square below",caps())
    save("costs","j method K first second upper_square target_square below",costs())
    save("controls","j width A J rms_square_low rms_square_high critical_fourth_low passes",controls())
