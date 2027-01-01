"""Exact left receiver for two unit boxes under an exchange of launch profiles."""
from fractions import Fraction as Q


def left(c, x, y):
    # Two independent centered unit boxes with scaled widths |a| and |b|.
    a, b = (1+c)/2, (1-c)/2
    u, v = abs(a), abs(b)
    z = 1 - a*x - b*y + (u+v)/2
    if not u*v:
        return max(0, min(1, z/(u+v)))
    return sum(s*max(0, z-t)**2 for s, t in
               [(1, 0), (-1, u), (-1, v), (1, u+v)]) / (2*u*v)


if __name__ == "__main__":
    for i in range(-200, 201):
        c = Q(i, 100)
        p, q = left(c, 0, 2), left(c, 2, 0)
        assert p + q == 1
        assert (p == q) == (c == 0)
        if abs(c) >= Q(1, 2):
            assert abs(p-q) == 1
        else:
            assert abs(p-q) == (4*abs(c)-5*c*c)/(1-c*c)
        if i in (-200, -100, 0, 1, 25, 50, 100, 200):
            print("speed, first left, second left", c, p, q)
    print("401 rational speeds checked")
