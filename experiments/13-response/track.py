"""Label the two regions once, then follow each local concentration of power."""
import numpy as np


def _regions(power, coord):
    """Half-peak components in descending integrated power, as in cloud.pair."""
    high = np.pad(power >= power.max()/2, 1)
    n = len(high)
    cells = set(np.flatnonzero(high).tolist())
    regions = []
    while cells:
        component = [cells.pop()]
        for i in component:
            for d in (1, -1, n, -n, n*n, -n*n):
                if i+d in cells:
                    cells.remove(i+d)
                    component.append(i+d)
        xyz = np.array(np.unravel_index(component, high.shape))-1
        weight = power[tuple(xyz)]
        regions.append((weight.sum(), coord[xyz]@weight/weight.sum()))
    return sorted(regions, key=lambda r: r[0], reverse=True)


def _window(coord, center):
    low = np.searchsorted(coord, center-8)
    high = np.searchsorted(coord, center+8, side="right")
    box = tuple(slice(a, b) for a, b in zip(low, high))
    x, y, z = [coord[s]-c for s, c in zip(box, center)]
    return box, (x[:, None, None], y[None, :, None], z[None, None, :])


def initial_centers(power, q, coord):
    """Label the two largest components by their signed charge within radius 8."""
    regions = _regions(power, coord)
    if len(regions) < 2:
        raise ValueError("Need two half-peak regions to initialize the tracks")

    def charge(center):
        box, (x, y, z) = _window(coord, center)
        return q[box][x*x+y*y+z*z <= 64].sum()

    return np.array(sorted((c for _, c in regions[:2]), key=charge))


def follow(power, coord, first_side):
    """Centroids weighted by |v|⁴ on each side of the fixed time-40 bisector."""
    weights = np.square(power)
    centers = []
    for region in (first_side, ~first_side):
        w = weights*region
        marginals = np.array([w.sum(axis=axes) for axes in ((1, 2), (0, 2), (0, 1))])
        centers.append(marginals@coord / marginals[0].sum())
    return np.array(centers)


def controls():
    coord = (np.arange(64)-31.5)*.75
    p = np.zeros((64,)*3)
    p[0, 0, 0] = 1
    p[0, 0, 1] = .5
    p[0, 1, 2] = .8
    p[-1, 0, 0] = .9
    regions = _regions(p, coord)
    assert [mass for mass, _ in regions] == [1.5, .9, .8]
    np.testing.assert_allclose(regions[0][1], coord[0]+np.array([0, 0, .25]))

    x, y, z = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)

    def bump(c):
        return np.exp(-((x-c[0])**2+(y-c[1])**2+(z-c[2])**2)/8)

    # The brighter region has less signed charge. Exchange the brightness
    # ranking while translating both peaks, including a subcell displacement.
    start = np.array([[-11., 1., .25], [10., -1., -.5]])
    left, right = map(bump, start)
    p = left+.7*right
    centers = initial_centers(p, .3*left+right, coord)
    np.testing.assert_allclose(centers, start, atol=.2)
    for i in range(1, 5):
        expected = start+i*np.array([[-.2, .6, .37], [.4, -.1, -.56]])
        left, right = map(bump, expected)
        p = (1-.17*i)*left+(.7+.1*i)*right
        centers = follow(p, coord, x < 0)
        np.testing.assert_allclose(centers, expected, atol=1e-5)
