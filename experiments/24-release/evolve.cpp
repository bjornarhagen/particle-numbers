// A real u and a complex v at every site. The outer nodes stay in vacuum.
// No reflection, rotation or permutation symmetry is imposed in the interior.
#include <algorithm>
#include <cmath>
#include <utility>

static double square(double x) { return x*x; }

extern "C" void evolve(int n, double h, double dt, int steps,
                       double *cur, double *old) {
    const int plane = n*n, size = n*plane;
    const double ratio = dt*dt/(h*h);
    for (int step = 0; step < steps; ++step) {
        for (int i = 1; i < n-1; ++i) for (int j = 1; j < n-1; ++j) {
            const int start = i*plane+j*n;
            const double *a = cur+start, *b = a+size, *c = b+size;
            double *u = old+start, *v = u+size, *w = v+size;
            for (int k = 1; k < n-1; ++k) {
                double d = 1-a[k]*a[k], power = b[k]*b[k]+c[k]*c[k];
                double f = d-4.5*power, g = 4.5*d-1-16*power;
                // Use differences to make the vacuum an exact equilibrium.
                auto lap = [=](const double *s) {
                    return (s[k-1]-s[k])+(s[k+1]-s[k])+(s[k-n]-s[k])
                          +(s[k+n]-s[k])+(s[k-plane]-s[k])+(s[k+plane]-s[k]);
                };
                u[k] = (2*a[k]-u[k])+ratio*lap(a)+dt*dt*f*a[k];
                v[k] = (2*b[k]-v[k])+ratio*lap(b)+dt*dt*g*b[k];
                w[k] = (2*c[k]-w[k])+ratio*lap(c)+dt*dt*g*c[k];
            }
        }
        std::swap(cur, old);
    }
}

extern "C" void observe(int n, double h, double dt, const double *cur,
                        const double *old, double *out) {
    const int size = n*n*n, center = n/2;
    const double *a = cur+size, *b = a+size;
    double total = 0, inner = 0, x = 0, y = 0, z = 0, sum = 0, odd = 0;
    for (int i = 1; i < n-1; ++i) for (int j = 1; j < n-1; ++j) {
        const double xy = square(i-center)+square(j-center);
        for (int k = 1; k < n-1; ++k) {
            int at = (i*n+j)*n+k, opposite = size-1-at;
            double q = old[size+at]*b[at]-old[2*size+at]*a[at];
            total += q;
            if (h*h*(xy+square(k-center)) <= 144) inner += q;
            double power = square(a[at])+square(b[at]);
            double weight = square(power);
            sum += weight;
            x += weight*(i-center);
            y += weight*(j-center);
            z += weight*(k-center);
            odd += square(power-(square(a[opposite])+square(b[opposite])));
        }
    }
    out[0] = total*h*h*h/dt;
    out[1] = inner*h*h*h/dt;
    out[2] = std::sqrt(square(a[size/2])+square(b[size/2]));
    out[3] = std::sqrt(odd/(4*sum));
    out[4] = h*std::sqrt(x*x+y*y+z*z)/sum;
}
