"""Use all terms through order six for a stronger coupling and a shifted sensor."""
from fractions import Fraction as Q
from sixth import expand, signal, sample, nodes
from triples import reader, dot
from tail import certify


def experiment():
    e = Q(1,8)
    t = e*e/16
    forms = expand()
    word = {0,3}
    original = nodes[0]
    row = reader(e,1)[2]
    radius = sum(map(abs,row))*certify(16,3)[0]*e**8
    try:
        for dx in (0,Q(1,10**9),Q(1,10**8)):
            nodes[0] = original+dx
            sample.cache_clear()
            value = sum(t**k * dot(row,v) for k,f in enumerate(forms,1)
                        for key,v in signal(f).items() if set(key)<=word)
            print("inverse 8, shift and range",float(dx),f"{float(value-radius):.8g}",
                  f"{float(value+radius):.8g}")
            if not dx:
                assert abs(value)+radius < Q(1,2)
            if dx==Q(1,10**8):
                assert abs(value)-radius > Q(1,2)
    finally:
        nodes[0] = original
        sample.cache_clear()


if __name__=="__main__":
    experiment()
