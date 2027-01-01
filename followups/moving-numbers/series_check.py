"""Extract the entire bilinear part of the unabridged sixth-order field calculation."""
from sixth import expand, signal
from triples import launch
from relative_series import terms


if __name__ == "__main__":
    layers = [signal(a) for a in expand()]
    words = [(1,0,0),(0,1,0),(0,0,1)]
    for i,g in enumerate(words):
        for j,h in enumerate(words):
            for a,b in zip(layers,terms(launch(g,1,-1),launch(h,1,1),2)):
                assert a.get((i,j+3),[0]*5)==b
    print("all 135 mixed coefficients including zeros agree with the full expansion")
