// Vacuum control for v. Same four-component layout and layer order as coupled.
// The two u components, friction and coupling are unused.
#include <utility>

extern "C" void linear(int n, double h, double dt, double, int steps,
                       double *cur, double *old, double) {
    const int plane = n*n, volume = n*plane;
    const double c = dt*dt/(h*h), center = 2-6*c-dt*dt;
    for (int step = 0; step < steps; ++step) {
        for (int d = 2; d < 4; ++d) {
            for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
                // At the reflecting walls, repeat the boundary cell.
                const int xm = i ? -plane : 0, xp = i+1 < n ? plane : 0;
                const int ym = j ? -n : 0, yp = j+1 < n ? n : 0;
                for (int k = 0; k < n; ++k) {
                    const int zm = k ? -1 : 0, zp = k+1 < n ? 1 : 0;
                    const int index = d*volume+i*plane+j*n+k;
                    const double *v = cur+index;
                    const double sum = v[xm]+v[xp]+v[ym]+v[yp]+v[zm]+v[zp];
                    old[index] = center*v[0]+c*sum-old[index];
                }
            }
        }
        std::swap(cur, old);
    }
}
