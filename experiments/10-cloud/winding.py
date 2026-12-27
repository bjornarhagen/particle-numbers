"""Measure phase circulation in the cloud without fitting a preferred plane."""
import numpy as np


# Zero-based probe IDs. Opposite normals trace the same circles in reverse.
NORMALS = np.array([
    (0, 0, 1), (1, 0, 0), (0, 1, 0),
    (1, 1, 0), (1, -1, 0), (1, 0, 1), (-1, 0, 1), (0, 1, 1), (0, -1, 1),
    (1, 1, 1), (1, -1, 1), (-1, 1, 1), (-1, -1, 1),
], dtype=float)
NORMALS /= np.linalg.norm(NORMALS, axis=1, keepdims=True)


def offsets(normals=NORMALS, radii=(4., 5., 6.)):
    first = np.eye(3)[np.argmin(abs(normals), axis=1)]
    first -= (first*normals).sum(axis=1, keepdims=True)*normals
    first /= np.linalg.norm(first, axis=1, keepdims=True)
    second = np.cross(normals, first)
    angle = 2*np.pi*np.arange(128)/128
    unit = first[:, None, :]*np.cos(angle[:, None]) + second[:, None, :]*np.sin(angle[:, None])
    return (unit[:, None, :, :]*np.array(radii)[None, :, None, None]).reshape(-1, 3)


OFFSETS = offsets()


def face_masks(v, h, center):
    """Pierced faces with all four vertices in the cube of half-width 6."""
    n = v.shape[1]
    lo = np.clip(np.ceil((center-6)/h+(n-1)/2).astype(int), 0, n)
    hi = np.clip(np.floor((center+6)/h+(n-1)/2).astype(int)+1, 0, n)
    a, b = v[(slice(None),)+tuple(map(slice, lo, hi))]
    phase = np.arctan2(b, a)/(2*np.pi)
    wraps = [np.rint(np.diff(phase, axis=k)) for k in range(3)]
    for i, j in ((0, 1), (1, 2), (2, 0)):
        yield lo, i, j, np.diff(wraps[i], axis=j) != np.diff(wraps[j], axis=i)


def faces_in_cube(v, h, center):
    return sum(np.count_nonzero(mask) for _, _, _, mask in face_masks(v, h, center))


def sample(v, sites):
    """Trilinear interpolation in grid coordinates."""
    n = v.shape[1]
    sites = np.clip(sites, 0, n-1).T
    lower = np.minimum(sites.astype(int), n-2)
    i, j, k = lower
    x, y, z = sites-lower

    # Interpolate Cartesian components before taking phases.
    def layer(a):
        return ((1-x)*((1-y)*v[:, i, j, a]+y*v[:, i, j+1, a])
                + x*((1-y)*v[:, i+1, j, a]+y*v[:, i+1, j+1, a]))

    return (1-z)*layer(k)+z*layer(k+1)


def measure(v, sites, groups):
    """Require agreement across concentric circles at both sampling densities."""
    n = v.shape[1]
    valid = ((sites >= 0) & (sites <= n-1)).reshape(groups, -1).all(axis=1)
    real, imag = sample(v, sites)
    phase = (np.arctan2(imag, real)/(2*np.pi)).reshape(groups, -1, 128)
    minimum = np.hypot(real, imag).reshape(groups, -1).min(axis=1)
    valid &= minimum > 0
    counts = []
    for p in (phase, phase[..., ::2]):
        diff = np.roll(p, -1, axis=-1)-p
        wraps = np.rint(diff)
        valid &= (abs(diff-wraps) < .25).all(axis=(1, 2))
        counts.append(-wraps.sum(axis=2))
    turns = counts[0][:, 0]
    for count in counts:
        valid &= (count == turns[:, None]).all(axis=1)
    return valid, turns, minimum


def scan(v, h, center):
    """Return face hits, strong agreeing triplets, strong unit triplets,
    best unit triplet's minimum amplitude, ID and signed turns, and strong z turns.
    The best unit triplet can be weak. Missing IDs and turns are None.
    """
    center = np.asarray(center)
    faces = faces_in_cube(v, h, center)
    sites = (OFFSETS+center)/h + (v.shape[1]-1)/2
    valid, turns, minimum = measure(v, sites, len(NORMALS))
    strong = valid & (minimum >= .10)
    unit = valid & (abs(turns) == 1)
    best_min, best_id, best_turn = 0., None, None
    if unit.any():
        best_id = int(np.argmax(np.where(unit, minimum, 0)))
        best_min = float(minimum[best_id])
        best_turn = int(turns[best_id])
    return (int(faces), int(strong.sum()), int((strong & unit).sum()), best_min,
            best_id, best_turn, int(turns[0]) if strong[0] else None)


def local(v, h, center):
    """Count strong transverse pairs per pierced face, not distinct vortex lines.

    Return count, strongest agreeing unit pair's minimum amplitude and its face
    center in physical coordinates. The strongest pair can itself be weak.
    """
    points = []
    for lo, i, j, mask in face_masks(v, h, np.asarray(center)):
        sites = np.argwhere(mask).astype(float)+lo
        sites[:, [i, j]] += .5
        points.append(sites)
    points = np.concatenate(points)
    count, best, position = 0, 0., (None, None, None)
    for start in range(0, len(points), 128):
        p = points[start:start+128]
        # Centered differences of the interpolant. Scale cancels on normalization.
        plus = (p[:, None, :]+.5*np.eye(3)).reshape(-1, 3)
        minus = (p[:, None, :]-.5*np.eye(3)).reshape(-1, 3)
        gradient = (sample(v, plus)-sample(v, minus)).reshape(2, len(p), 3)
        tangent = np.cross(*gradient)
        length = np.linalg.norm(tangent, axis=1)
        use = length > 0
        if not use.any():
            continue
        p = p[use]
        normals = tangent[use]/length[use, None]
        delta = offsets(normals, (1.5, 2.5)).reshape(len(p), -1, 3)
        sites = (p[:, None, :]+delta/h).reshape(-1, 3)
        valid, turns, minimum = measure(v, sites, len(p))
        strength = np.where(valid & (abs(turns) == 1), minimum, 0.)
        count += int(np.count_nonzero(strength >= .08))
        idx = strength.argmax()
        if strength[idx] > best:
            best = float(strength[idx])
            position = tuple(map(float, h*(p[idx]-(v.shape[1]-1)/2)))
    return count, best, *position


def controls():
    h = .5
    coord = (np.arange(48)-23.5)*h
    center = np.zeros(3)
    x, y, z = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)
    envelope = np.exp(-(x*x+y*y+z*z)/50)
    smooth = .5*envelope*np.exp(.2j*(x+y+z))
    assert scan(np.array([smooth.real, smooth.imag]), h, center) == (0, 13, 0, 0., None, None, 0)
    assert local(np.array([smooth.real, smooth.imag]), h, center) == (0, 0., None, None, None)

    f = (x+1j*y)*envelope/5
    v = np.array([f.real, f.imag])
    for sign in (1, -1):
        hits, resolved, units, strength, idx, turn, along_z = scan(v, h, center)
        assert hits == 24 and resolved >= units > 0 and strength > .5
        assert idx == 0 and turn == along_z == sign
        weak = scan(.01*v, h, center)
        assert weak[:3] == (24, 0, 0) and 0 < weak[3] < .01
        assert weak[4:] == (0, sign, None)
        pairs, best, px, py, pz = local(v, h, center)
        assert pairs == hits and best > .27 and px == py == 0 and abs(pz) == h/2
        faint = local(.01*v, h, center)
        assert faint[0] == 0 and np.isclose(faint[1], .01*best)
        v[1] *= -1

    shift = np.array([1.1, -1.3, .45])
    x, y, z = x-shift[0], y-shift[1], z-shift[2]
    tilted = ((x-y)/np.sqrt(2)+1j*(x+y-2*z)/np.sqrt(6))*np.exp(-(x*x+y*y+z*z)/50)/5
    check = scan(np.array([tilted.real, tilted.imag]), h, shift)
    assert check[0] > 0 and check[2] > 0 and check[3] > .5 and check[4:6] == (9, 1)
    pairs, best, *point = local(np.array([tilted.real, tilted.imag]), h, shift)
    assert 0 < pairs <= check[0] and best > .2 and np.linalg.norm(point-shift) < 1.
