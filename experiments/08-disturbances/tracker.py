"""Follow a bright pattern and count spatial turns in its moving plane."""
import numpy as np


def pose(power, coord, previous_normal):
    """Fit the plane of least spread to all cells, weighted by |v|⁴."""
    weight = power**2
    xy, xz, yz = (weight.sum(axis=k) for k in (2, 1, 0))
    total = xy.sum()
    if not total > 0:
        raise ValueError("Cannot track a field with zero power")
    marginal = np.array([xy.sum(axis=1), xy.sum(axis=0), xz.sum(axis=0)])
    center = marginal @ coord / total
    x, y, z = coord - center[:, None]
    cov = np.diag(np.sum(marginal * (coord-center[:, None])**2, axis=1))
    cov[0, 1] = cov[1, 0] = x @ xy @ y
    cov[0, 2] = cov[2, 0] = x @ xz @ z
    cov[1, 2] = cov[2, 1] = y @ yz @ z
    values, axes = np.linalg.eigh(cov/total)
    small, middle, large = np.maximum(values, 0)
    normal = axes[:, 0]
    # The sign of an eigenvector is arbitrary. Keep the winding orientation.
    if normal @ previous_normal < 0:
        normal = -normal
    gap = (middle-small)/large if large else 0.
    elongation = (large-middle)/(large+middle) if large else 0.
    return center, normal, gap, elongation


def probe(v, h, center, normal, gap, radius):
    """Return minimum |v| and signed turns. None denotes an unresolved test."""
    n = v.shape[1]
    extent = radius*np.sqrt(np.maximum(0., 1-normal**2))
    if gap < .05 or np.any(abs(center)+extent > (n-1)*h/2):
        return None, None
    # Start on a projected coordinate axis and traverse a right-handed circle.
    e1 = np.eye(3)[np.argmin(abs(normal))]
    e1 -= (e1 @ normal)*normal
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(normal, e1)
    angle = 2*np.pi*np.arange(128)/128
    circle = center[:, None] + radius*(np.outer(e1, np.cos(angle)) + np.outer(e2, np.sin(angle)))
    sites = np.clip(circle/h + (n-1)/2, 0., n-1)
    lower = np.minimum(sites.astype(int), n-2)
    i, j, k = lower
    x, y, z = sites-lower
    # Interpolate the two components before computing any angles.
    def layer(a):
        return ((1-x)*((1-y)*v[:, i, j, a]+y*v[:, i, j+1, a])
                + x*((1-y)*v[:, i+1, j, a]+y*v[:, i+1, j+1, a]))
    real, imag = (1-z)*layer(k) + z*layer(k+1)
    path = real + 1j*imag
    minimum = abs(path).min()
    turns = []
    for p in (path, path[::2]):
        steps = np.angle(np.roll(p, -1)*p.conj())
        if minimum < .01 or abs(steps).max() >= np.pi/2:
            return minimum, None
        turns.append(round(steps.sum()/(2*np.pi)))
    return minimum, turns[0] if turns[0] == turns[1] else None


def controls():
    """A translated, tilted ring with the same power for three windings."""
    h = .5
    coord = (np.arange(80)-39.5)*h
    target = np.array([6., -2., 1.])
    axis = np.array([.36, .48, .8])
    x, y, z = np.meshgrid(*(coord-t for t in target), indexing="ij", sparse=True)
    a, b = .8*x-.6*y, .48*x+.64*y-.6*z
    field = (a+1j*b)*np.exp(-(x*x+y*y+z*z)/50)/5
    center, normal, gap, elongation = pose(abs(field)**2, coord, np.array([0., 0., 1.]))
    np.testing.assert_allclose(center, target, atol=.001)
    np.testing.assert_allclose(normal, axis, atol=.001)
    assert abs(gap-2/3) < .001 and elongation < .001
    for turns, f in ((-1, field.conj()), (0, abs(field)), (1, field)):
        v = np.array([f.real, f.imag])
        for radius in (4, 5, 6):
            minimum, measured = probe(v, h, center, normal, gap, radius)
            assert minimum > .5 and measured == turns
    assert probe(v, h, center, -normal, gap, 5)[1] == -1
    assert probe(.001*v, h, center, normal, gap, 5)[1] is None
    assert probe(v, h, center, normal, .04, 5) == (None, None)
    assert probe(v, h, center, normal, gap, 20) == (None, None)
