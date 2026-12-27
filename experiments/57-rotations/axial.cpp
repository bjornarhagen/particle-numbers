// Two fields on cylindrical cells. Store u, Re(v), Im(v) in three planes.
#include <utility>

static inline double sq(double x) { return x*x; }

template<bool measure>
static void run(int nr, int nz, double h, double dt, int steps, double *cur,
                double *old, const double *gamma, double *out) {
    const int n = nr*nz;
    const double c = dt*dt/(h*h);
    for (int step=0; step<(measure ? 1 : steps); ++step) {
        for (int i=0; i<nr; ++i) {
            const int rm = i ? -nz : 0, rp = i+1<nr ? nz : 0;
            const double left = i/(i+.5), right = (i+1)/(i+.5);
            const double volume = 6.283185307179586*(i+.5)*h*h*h;
            double energy = 0., half = 0., loss[2] = {}, work = 0., defect = 0.;
            if constexpr (!measure) {
                // Positive flux increases charge on the right.
                const int a = i*nz+nz/2-1;
                out[2] += volume*dt/(h*h)*(cur[a+n+1]*cur[a+2*n]-cur[a+2*n+1]*cur[a+n]);
            }
            for (int j=0; j<nz; ++j) {
                const int zm = j ? -1 : 0, zp = j+1<nz ? 1 : 0;
                const int k = i*nz+j;
                const double a = .5*dt*gamma[k], inv = 1/(1+a);
                const double u = cur[k], x = cur[k+n], y = cur[k+2*n];
                const double d = 1-u*u, p = x*x+y*y, fu = d-4.5*p, fv = 4.5*d-16*p;
                double delta[3], diss = 0., diff[3];
                if constexpr (measure) {
                    energy += .5*p+.25*(fu*d-fv*p);
                    half += .5*(x*old[k+n]+y*old[k+2*n])
                           +.25*(fu*(1-sq(old[k]))-fv*(sq(old[k+n])+sq(old[k+2*n])));
                }
                for (int m=0; m<3; ++m) {
                    const double *f = cur+k+m*n;
                    double *b = old+k+m*n;
                    // Axis flux vanishes at i=0. Outer faces have reflecting ghosts.
                    const double lap = left*(f[rm]-f[0])+right*(f[rp]-f[0])
                                     +(f[zm]-f[0])+(f[zp]-f[0]);
                    const double next = inv*(2*f[0]+c*lap+dt*dt*(m ? fv-1 : fu)*f[0]-(1-a)*b[0]);
                    delta[m] = next-b[0];
                    if constexpr (measure) {
                        energy += sq(delta[m])/(8*dt*dt)
                                +(right*sq(f[rp]-f[0])+sq(f[zp]-f[0]))/(2*h*h);
                        half += sq(f[0]-b[0])/(2*dt*dt)
                              +(right*(f[rp]-f[0])*(b[rp]-b[0])
                                +(f[zp]-f[0])*(b[zp]-b[0]))/(2*h*h);
                    } else {
                        diss += sq(delta[m]);
                        diff[m] = sq(next-f[0])-sq(f[0]-b[0]);
                        b[0] = next;
                    }
                }
                if constexpr (!measure) {
                    loss[j>=nz/2] += .5*gamma[k]*(x*delta[2]-y*delta[1]);
                    work += gamma[k]*diss/(4*dt);
                    defect -= .25*(fu*diff[0]+fv*(diff[1]+diff[2]));
                }
            }
            if constexpr (measure) {
                out[0] += volume*energy;
                out[1] += volume*half;
            } else {
                out[0] += volume*loss[0];
                out[1] += volume*loss[1];
                out[3] += volume*work;
                out[4] += volume*defect;
            }
        }
        std::swap(cur, old);
    }
}

extern "C" void axial(int nr, int nz, double h, double dt, int steps, double *cur,
                      double *old, const double *gamma, double *out) {
    auto kernel = steps ? run<false> : run<true>;
    kernel(nr, nz, h, dt, steps, cur, old, gamma, out);
}
