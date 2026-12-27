// Reflecting, cell-centred stencil from experiment 02, now for two planar fields.
#include <utility>

extern "C" void coupled(int n, double h, double dt, double friction, int steps,
                        double *cur, double *old, double g) {
    const int plane = n*n, volume = plane*n;
    const double a = dt*friction/2, scale = 1/(1+a), c = dt*dt/(h*h);
    for (int step = 0; step < steps; ++step) {
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
            // At a wall the missing neighbour equals the boundary cell.
            const int xm = i ? -plane : 0, xp = i+1 < n ? plane : 0;
            const int ym = j ? -n : 0, yp = j+1 < n ? n : 0;
            for (int k = 0; k < n; ++k) {
                const int zm = k ? -1 : 0, zp = k+1 < n ? 1 : 0;
                const int id = i*plane + j*n + k;
                const double x = cur[id], y = cur[id+volume];
                const double r = cur[id+2*volume], s = cur[id+3*volume];
                const double deficit = 1-x*x-y*y, v2 = r*r+s*s;
                const double mu = 2-6*c + dt*dt*(deficit-g*v2);
                const double mv = 2-6*c + dt*dt*(g*deficit-1-16*v2);
                for (int d = 0; d < 4; ++d) {
                    const int index = id + d*volume;
                    const double *p = cur + index;
                    const double m = d < 2 ? mu : mv;
                    const double neighbours = p[xm]+p[xp]+p[ym]+p[yp]+p[zm]+p[zp];
                    old[index] = (m*p[0]+c*neighbours-(1-a)*old[index])*scale;
                }
            }
        }
        std::swap(cur, old);
    }
}
