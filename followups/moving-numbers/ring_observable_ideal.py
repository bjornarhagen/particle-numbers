"""Compute the visible row space of source distributions by finite closure."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_four_signatures import point, donor
from ring_hidden_family import family
from ring_positive import table
from ring_eight_readings import basis
from ring_interval_words import op


def independent(rows):
    return [rows[j] for j in basis(rows)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def span(T,p=F(1)):
    n = len(T)
    names = range(n)
    blocks = [(a,) for a in names]+list(combinations_with_replacement(names,2))
    rows = independent([[1]*n]+[[donor(T,p,a,i) for i in names] for a in names])
    ranks = [len(rows)]
    todo = rows
    while todo and len(rows)<n:
        pending = []
        for block in blocks:
            cols = [op(T,p,block,point(n,i)) for i in names]
            for row in todo:
                pending.append([dot(row,col) for col in cols])
        old = len(rows)
        rows = independent(rows+pending)
        todo = rows[old:]
        ranks.append(len(rows))
    visible = independent([[dot(row,col) for col in T[a]] for row in rows for a in names])
    return rows,visible,ranks


if __name__=="__main__":
    for t in (family(0),family(1),table(3,F(1,24),0),table(3,F(1,24),F(1,12))):
        u,v,r = span(t)
        assert len(v)==len(t)-1
        print("names, successive word ranks, visible rank",len(t),r,len(v))
