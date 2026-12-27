"""Follow a path through all three phase maps from experiment 11 at fixed totals."""
import numpy as np

from cloud import Q, initial, noise
from phase import canonical, moments


def prepare(h, width, seed):
    """Reuse a seed's fields, charge weights and target values across releases."""
    coord = (np.arange(round(2*width/h))+.5)*h-width
    return PhasePath(coord, seed)


class PhasePath:
    def __init__(self, coord, seed):
        self.coord = coord
        self.h = coord[1]-coord[0]
        self.grid = np.meshgrid(coord, coord, coord, indexing="ij", sparse=True)
        x, y, z = self.grid
        self.source, self.jump = initial(coord, "offset", seed)
        self.amplitude = np.hypot(*self.source[2:])
        _, phase_noise, _ = noise(coord, seed)
        self.base = .35*phase_noise
        self.offset = np.tanh(x/2.4)*(1.5+2.4*np.tanh(y/16))
        self.radial = (.0175/2)*(x*x+y*y+z*z)
        self.target = moments(coord, self.amplitude, self.base+self.offset)[0]
        self.weights = []
        for i in range(3):
            a = np.moveaxis(self.amplitude, i, 0)
            self.weights.append(np.moveaxis(a[1:]*a[:-1], 0, i)*self.h**2/Q)

    def _system(self, theta, slopes):
        """Bond sums from phase.moments, with the mixed shape as column seven."""
        values, jac = np.zeros(7), np.zeros((7, 7))
        for i, weight in enumerate(self.weights):
            j, k = (i+1)%3, (i+2)%3
            y, z = self.grid[j], self.grid[k]
            delta = np.diff(theta, axis=i)
            sine, cosine = weight*np.sin(delta), weight*np.cos(delta)
            values[i] = sine.sum()
            values[3+j] += (sine*z).sum()
            values[3+k] -= (sine*y).sum()
            values[6] += (weight.sum()-cosine.sum())/self.h
            for col, slope in ((i, 1), (3+j, z), (3+k, y), (6, slopes[i])):
                grad = self.h*cosine*slope
                jac[i, col] += grad.sum()
                jac[3+j, col] += (grad*z).sum()
                jac[3+k, col] -= (grad*y).sum()
                jac[6, col] += (sine*slope).sum()
        return values-self.target, jac

    def at(self, s):
        """Return fields, maximum bond jump, (x,y,z,yz,zx,xy,beta) and fit error."""
        if not -1 <= s <= 1:
            raise ValueError("Path coordinate must be in [-1, 1]")
        if s == 0:
            f, jump = self.source.copy(), self.jump
            p, error = np.array([0., 0., 0., 0., 0., 0., 1.]), 0.
        else:
            # s = ±1 recovers the two radial signs from phase.match.
            c = 0. if abs(s) == 1 else np.cos(np.pi*s/2)
            shape = c*self.offset + np.sin(np.pi*s/2)*self.radial
            slopes = [np.diff(shape, axis=i)/self.h for i in range(3)]
            p = (1-c)*np.array([*self.target[:3], 0, 0, .013, .019/.0175])
            p[6] += c
            x, y, z = self.grid
            for _ in range(12):
                linear = p[0]*x + p[1]*y + p[2]*z
                shear = p[3]*y*z + p[4]*z*x + p[5]*x*y
                theta = self.base + (linear+shear+p[6]*shape)
                residual, jac = self._system(theta, slopes)
                error = np.max(abs(residual))
                if error < 1e-11 and p[6] > 0:
                    break
                p += np.linalg.solve(jac, -residual)
            else:
                raise ArithmeticError(f"Could not match cloud at s={s}")
            jump = max(abs(np.diff(theta, axis=i)).max() for i in range(3))
            f = self.source.copy()
            f[2], f[3] = self.amplitude*np.cos(theta), self.amplitude*np.sin(theta)

        assert jump < np.pi/2
        np.testing.assert_allclose(np.hypot(*f[2:]), self.amplitude, atol=1e-14, rtol=0)
        np.testing.assert_allclose(canonical(f, self.coord), self.target[:6], atol=2e-11, rtol=0)
        return f, jump, p, error
