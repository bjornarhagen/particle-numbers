"""Check sharpness in four species, then compare all labels with the bath test."""
from fractions import Fraction as Q
from drop_associativity import readings
from square_test import fit
from blind_tables import table, mixing


if __name__=="__main__":
    for q in (Q(2),Q(3,2),Q(101,100)):
        w=(1,1/q,1/q,q)
        assert (w[1]/q,w[2]/q,q*w[3])==tuple(v*v for v in w[1:])
        assert q*w[3]/(w[1]*w[2])==q**4
    for cap in (1,2):
        square={z for z in fit(cap) if mixing(table(z))}
        bath={z for z,ok in readings(cap) if ok}
        assert square==bath
        print("cap and matching labeled tables",cap,len(bath))
