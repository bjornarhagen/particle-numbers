"""Stress a high-degree calibration with worst signs on the silence record."""
from fractions import Fraction as Q
from view_samples import design, interpolation
from view_rate import weights
from triples import dot


if __name__=="__main__":
    c=Q(1,10)
    delta=Q(3,16)
    noise=Q(1,10**15)
    for m in (3,5,7,9,11,13):
        const,cols=interpolation(m)
        row=[dot(col,weights(m,c,delta)) for col in cols]
        errors=[noise if w>0 else -noise for w in row]
        val=dot(row,errors)
        err,norm=design(m,c,delta)
        assert val==noise*norm
        print("samples, noise on silence, uniform total",m+1,float(val),float(val+err))
        if m==5:
            assert val+err<Q(31,10**8)
        if m==11:
            assert val>10**5
