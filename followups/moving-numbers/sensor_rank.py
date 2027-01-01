"""Classify the required independent fourth-order coefficient functions."""
from itertools import product
from fractions import Fraction as Q
from moments import response
from triples import launch


def rank(rows):
    a = [list(row) for row in rows]
    k = 0
    for col in range(len(rows[0])):
        pivot = next((j for j in range(k,len(a)) if a[j][col]),None)
        if pivot is None:
            continue
        a[k],a[pivot] = a[pivot],a[k]
        r = a[k]
        for j in range(k+1,len(a)):
            if a[j][col]:
                factor = Q(a[j][col],r[col])
                a[j] = [x-y*factor for x,y in zip(a[j],r)]
        k += 1
        if k==len(a):
            break
    return k


def coefficients(x,y):
    d,w = response(launch(x,1,-1),launch(y,1,1))
    return (d,w[1],w[2],w[3],w[4])


if __name__=="__main__":
    words = list(product((0,1),repeat=3))
    rows = []
    for pair in product(words,repeat=2):
        values = coefficients(*pair)
        if rank(rows+[values])>len(rows):
            rows.append(values)
            print("independent test",pair)
        if len(rows)==5:
            break
    assert len(rows)==5
