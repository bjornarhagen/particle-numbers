"""Prior 180 inputs re-created verbatim from the internal loop review. Plus extra tests."""
import math
import itertools
import numpy as np

TAU=math.tau

def grid(n):
    return (np.arange(n)[:,None]+np.sqrt(2)/10)/n,(np.arange(n)[None,:]+np.sqrt(3)/10)/n


def prepared(n):
    x,y=grid(n)
    u=6*x+9*y
    return [('fold',u-.5+.25*np.sin(TAU*u),6,9),
            ('same-mask',3*(u-.5)-.25*np.sin(TAU*u),18,27),
            ('affine',u-.5,6,9)]


def base(n):
    x,y=grid(n)
    t=2*x+3*y
    return prepared(n)+[
        ('separate',-2*x+3*y+.137+.55*np.sin(3*TAU*x)+.61*np.cos(2*TAU*y),-2,3),
        ('one-extra-pair',3*t-np.sin(TAU*t),6,9),
        ('one-zero-fold',3*x-.5+.25*np.sin(3*TAU*x)+.01*np.cos(TAU*y),3,0),
        ('two-zero-pair',.13*np.sin(TAU*(2*x-3*y)),0,0),
        ('constant',.13+0*x+0*y,0,0),
        ('singular-touch',.25*(1-np.cos(TAU*x))+0*y,0,0),
        ('negative',-8*x-12*y+.137,-8,-12),
        ('pure-vertical',0*x-13*y+.2,0,-13),
        ('boundary',31*x+32*y+.07,31,32)]


def held(n):
    x,y=grid(n)
    X=x+.081*np.sin(TAU*(y+.12))
    Y=y+.073*np.cos(2*TAU*X)
    out=[]
    for a,b in [(-17,29),(30,-18),(-32,-32),(32,0),(0,-31),(0,0),(-14,21),(23,23)]:
        w=a*X+b*Y+.23
        out.extend([('sheared',w,a,b),
                    ('mixed',a*x+b*y+.8*np.sin(TAU*(3*x-2*y))+
                     .26*np.cos(TAU*(9*x+5*y))+.04*np.sin(TAU*(21*x-7*y)),a,b),
                    ('folded',a*x+b*y+.23-.25*np.sin(TAU*(a*x+b*y+.23)),a,b)])
    return out


def separate(n):
    x,y=grid(n)
    ripples=[0,.05*np.sin(TAU*x)+.035*np.cos(TAU*y),
             .35*np.sin(2*TAU*x)+.31*np.cos(3*TAU*y),
             .55*np.sin(3*TAU*x+.12)+.15*np.cos(5*TAU*x)+
             .61*np.cos(2*TAU*y+.07)-.14*np.sin(4*TAU*y)]
    return [(f'separate-{j}',a*x+b*y+.137+r,a,b)
            for a,b in itertools.product([-3,-2,-1,1,2,3],repeat=2) for j,r in enumerate(ripples)]



def extra(n):
    x,y=grid(n)
    rows=[]
    for a,b in [(32,-31),(-31,-30),(-1,32),(0,32),(-32,0),(0,0),(-25,30),
                (3,-27),(-29,-29),(-16,24),(6,9),(18,27)]:
        t=a*x+b*y
        v=t+.171+.19*np.sin(TAU*(x-3*y))+.34*np.sin(TAU*(5*x+2*y+.211))
        w=t-.257+.086*np.sin(TAU*(13*x-11*y))+.055*np.cos(TAU*(17*x+13*y))
        rows.extend([('new-cross',v,a,b),('new-short',w,a,b)])
    return rows


def all_inputs(n):
    return base(n)+held(n)+separate(n)+extra(n)
