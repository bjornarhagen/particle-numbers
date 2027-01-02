"""Small box check without supplying any candidate weights."""
from itertools import product
from scalar_identification import preserves
from three_readings import BINARY
from weight_cost import SIX


if __name__=="__main__":
    for T in (BINARY,SIX):
        found=[(1,)+r for r in product(range(-6,17),repeat=3) if preserves(T,(1,)+r)]
        assert len(found)==3
        print("direct scan",found)
