"""Discrete charge crossing the fixed bisector of the two initial centers."""
import numpy as np


class Exchange:
    """Integrate signed bond currents in the undamped solver's charge units.

    The first side includes ties. Forward is positive charge flowing out of
    that side. Summing each sign separately counts recrossings and radiation.
    """

    def __init__(self, coord, centers, dt):
        a, b = np.asarray(centers)
        if np.array_equal(a, b):
            raise ValueError("Separate centers are required")
        mid = (a+b)/2
        x, y, z = [(coord-c)*u for c, u in zip(mid, b-a)]
        self.mask = x[:, None, None]+y[None, :, None]+z[None, None, :] <= 0
        # Only interior bonds can carry current. A reflecting ghost cell has
        # the same value as its neighbor, hence zero current at the wall.
        n = len(coord)
        pairs = []
        for axis, stride in enumerate((n*n, n, 1)):
            ijk = np.nonzero(np.diff(self.mask, axis=axis))
            i = np.ravel_multi_index(ijk, self.mask.shape)
            j = i+stride
            left = self.mask[ijk]
            pairs.append((np.where(left, i, j), np.where(left, j, i)))
        self.src, self.dst = np.concatenate(pairs, axis=1)
        self.scale = dt*(coord[1]-coord[0])
        self.forward = self.backward = 0.

    def observe(self, f):
        """Call once before each solver step, using the current time layer."""
        r, s = f[2].ravel(), f[3].ravel()
        i, j = self.src, self.dst
        # q_i(t+dt/2) - q_i(t-dt/2) = -sum_j F_ij(t).
        flux = self.scale*(s[i]*r[j]-r[i]*s[j])
        self.forward += np.maximum(flux, 0).sum()
        self.backward -= np.minimum(flux, 0).sum()

    def first(self, q):
        """Sum cell charges on the first side, including their volume factor."""
        return q[self.mask].sum()


def controls():
    h, dt = .75, .25
    coord = h*np.arange(-2, 3)
    meter = Exchange(coord, [(-1, 0, 0), (1, 0, 0)], dt)
    f = np.zeros((4, 5, 5, 5))
    f[3, :3] = f[2, 3:] = 1
    meter.observe(f)
    assert meter.forward == 25*h*dt and meter.backward == 0
    meter.observe(f[[0, 1, 3, 2]])
    assert meter.forward == meter.backward == 25*h*dt

    # Check both signs on an oblique cut against a direct time update.
    meter = Exchange(coord, [(1, -1, 0), (-1, 1, 1)], dt)
    rng = np.random.default_rng(13)
    old, f = rng.normal(scale=.1, size=(2, 4, 5, 5, 5))

    def charge(a, b):
        return (a[2]*b[3]-a[3]*b[2])*(h**3/dt)

    start = meter.first(charge(old, f))
    for _ in range(5):
        meter.observe(f)
        padded = np.pad(f, ((0, 0), (1, 1), (1, 1), (1, 1)), mode="edge")
        lap = np.diff(padded[:, :, 1:-1, 1:-1], 2, axis=1)
        lap += np.diff(padded[:, 1:-1, :, 1:-1], 2, axis=2)
        lap += np.diff(padded[:, 1:-1, 1:-1, :], 2, axis=3)
        old, f = f, (2-dt**2)*f-old+(dt/h)**2*lap
        change = meter.first(charge(old, f))-start
        assert abs(change-(meter.backward-meter.forward)) < 1e-12
    assert meter.forward > 0 and meter.backward > 0
