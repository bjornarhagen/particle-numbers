"""Find strong local circulation around pierced grid faces anywhere in the box."""
import numpy as np


ANGLE = (2*np.pi/128)*np.arange(128)
COS, SIN = np.cos(ANGLE), np.sin(ANGLE)


def faces(v, h, limit):
    """Grid coordinates of all face centers with nonzero wrapped circulation."""
    n = v.shape[1]
    middle = (n-1)/2
    # A vertex can be half a cell beyond the cut on face centers.
    margin = 0 if limit is None else max(0, int(np.floor(middle-limit/h-.5)))
    box = slice(margin, n-margin)
    a, b = v[:, box, box, box]
    angle = np.arctan2(b, a)/(2*np.pi)
    wraps = [np.rint(np.diff(angle, axis=k)).astype(np.int8) for k in range(3)]
    points = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        mask = np.diff(wraps[i], axis=j) != np.diff(wraps[j], axis=i)
        p = np.argwhere(mask).astype(float)+margin
        p[:, i] += .5
        p[:, j] += .5
        points.append(p)
    p = np.concatenate(points)
    if limit is not None:
        p = p[np.max(abs(p-middle), axis=1)*h <= limit]
    return p


def sample(grid, xyz):
    """Trilinearly interpolate the complex field. Coordinates have axis first."""
    n = len(grid)
    base = np.minimum(xyz.astype(np.intp), n-2)
    x, y, z = xyz-base
    i, j, k = base
    origin = (i*n+j)*n+k

    def side(site):
        return ((1-y)*((1-z)*grid.take(site)+z*grid.take(site+1))
                + y*((1-z)*grid.take(site+n)+z*grid.take(site+n+1)))

    return (1-x)*side(origin)+x*side(origin+n*n)


def frame(grid, points):
    """Centered gradients over one cell give an estimate of the local tangent."""
    p = points.T[:, :, None]
    shift = .5*np.eye(3)[:, None, :]
    g = sample(grid, np.minimum(p+shift, len(grid)-1))-sample(grid, np.maximum(p-shift, 0))
    tangent = np.cross(g.real, g.imag)
    length = np.linalg.norm(tangent, axis=1)
    use = length > 0
    normal = tangent[use]/length[use, None]
    first = np.eye(3)[np.argmin(abs(normal), axis=1)]
    first -= np.sum(first*normal, axis=1, keepdims=True)*normal
    first /= np.linalg.norm(first, axis=1, keepdims=True)
    return points[use], normal, first, np.cross(normal, first)


def rings(grid, h, basis, radii, threshold):
    """Require the same resolved unit turn on all circles in a group."""
    points, normals, first, second = basis
    active = np.arange(len(points))
    turns = np.zeros(len(points))
    strength = np.full(len(points), np.inf)

    def probe(radius, step):
        direction = (first[active].T[:, :, None]*COS[::step]
                     + second[active].T[:, :, None]*SIN[::step])
        xyz = points[active].T[:, :, None]+(radius/h)*direction
        inside = ((xyz >= 0) & (xyz <= len(grid)-1)).all(axis=(0, 2))
        wave = sample(grid, xyz[:, inside])
        minimum = abs(wave).min(axis=1)
        strong = minimum >= threshold
        return active[inside][strong], wave[strong], minimum[strong]

    # Four spokes from the actual 128-point circle reject faint candidates cheaply.
    active, _, _ = probe(radii[0], 32)
    for radius in radii:
        if not len(active):
            break
        active, wave, minimum = probe(radius, 1)
        strength[active] = np.minimum(strength[active], minimum)
        for step in (2, 1):
            samples = wave[:, ::step]
            links = samples.conj()*np.roll(samples, -1, axis=1)
            winding = np.rint(np.angle(links).sum(axis=1)/(2*np.pi))
            valid = (links.real > 0).all(axis=1) & (abs(winding) == 1)
            valid &= (turns[active] == 0) | (turns[active] == winding)
            turns[active] = winding
            active = active[valid]
            wave = wave[valid]
    centers = (points[active]-(len(grid)-1)/2)*h
    oriented = normals[active]*turns[active, None]
    return np.column_stack((centers, oriented, strength[active]))


def scan(v, h, limit=None):
    """Return the candidate count and two tables of x,y,z,nx,ny,nz,strength.

    v has shape (2,n,n,n). The optional cut applies to the largest absolute
    center coordinate in physical units. The circles must fit inside the grid.
    Each qualifying face is a row, with its normal oriented for positive turns.
    """
    if h <= 0 or (limit is not None and limit < 0):
        raise ValueError("Expected positive spacing and a nonnegative search limit")
    p = faces(v, h, limit)
    blank = np.empty((0, 7))
    if not len(p):
        return 0, blank, blank.copy()
    grid = v[0]+1j*v[1]
    small, main = [], []
    for start in range(0, len(p), 1024):
        basis = frame(grid, p[start:start+1024])
        small.append(rings(grid, h, basis, (1.5, 2.5), .08))
        main.append(rings(grid, h, basis, (6., 4., 5.), .10))
    return len(p), np.concatenate(small), np.concatenate(main)


def controls():
    """Known circulation, position, direction and amplitude on a cell-centered grid."""
    h = .75
    coord = (np.arange(40)-19.5)*h
    x, y, z = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)

    def detect(field, limit=None):
        wave = np.broadcast_to(field, (40, 40, 40))
        return scan(np.array([wave.real, wave.imag]), h, limit=limit)

    def empty(result, count):
        faces, small, main = result
        assert faces == count and small.shape == main.shape == (0, 7)

    empty(detect(.3*np.exp(.8j*(x+y+z))), 0)
    axis = x-6+1j*(y+3.75)
    empty(detect(.08*axis, 5.99), 0)
    empty(detect(.01*axis, 6), 16)
    # The face center lies exactly at the cut. Its circles extend beyond it.
    count, small, main = detect(.08*axis, 6)
    assert count == 16
    for rows, strength in ((small, .12), (main, .32)):
        assert rows.shape == (16, 7)
        assert np.all(rows[:, :2] == [6, -3.75])
        assert np.all(rows[:, 2] == coord[12:28])
        assert np.all(rows[:, 3:6] == [0, 0, 1])
        np.testing.assert_allclose(rows[:, 6], strength, rtol=1e-12)
    _, small, main = detect(.04*axis, 6)
    assert len(small) == 0 and len(main) == 16
    _, small, main = detect(.2*axis*np.exp(-abs(axis)**2/8), 6)
    assert len(small) == 16 and len(main) == 0
    # A larger circle would run off the grid. Do not clip it to the boundary.
    count, small, main = detect(.08*(x-10.5+1j*y))
    assert count == len(small) == 40 and not len(main)

    # An off-axis line, translated between grid nodes. Conjugation reverses
    # the oriented normal. Global phase rotation changes neither test.
    normal = np.array([.77, -.23, .595])
    normal /= np.linalg.norm(normal)
    first = np.cross(normal, [0., 0., 1.])
    first /= np.linalg.norm(first)
    shift = np.array([4.2, -3.6, 2.7])
    coeff = first+1j*np.cross(normal, first)
    tilted = .15*sum(a*(r-s) for a, r, s in zip(coeff, (x, y, z), shift, strict=True))
    for sign in (1, -1):
        count, small, main = detect(np.exp(.63j)*(tilted.real+1j*sign*tilted.imag), 8)
        assert count == len(small) == len(main) and count > 10
        for rows in (small, main):
            assert abs(rows[:, 3:6]-sign*normal).max() < 1e-12
            distance = np.linalg.norm(np.cross(rows[:, :3]-shift, normal), axis=1)
            assert distance.max() <= h/np.sqrt(2)

    # Opposite lines cancel on the outer circle. One good radius is insufficient.
    empty(detect((x+.75+1j*y)*(x-1.5-1j*y)), 80)
    # Two additional zeros at y = ±sqrt(10) change the larger circle's turn
    # even though both scales use the same central face and gradient.
    count, small, main = detect(.17*(x+1j*y*(1-.1*(x*x+y*y))), .6)
    assert count == len(small) == len(main) == 2
    assert np.all(small[:, 5] == 1) and np.all(main[:, 5] == -1)
