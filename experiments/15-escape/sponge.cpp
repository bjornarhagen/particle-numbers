// Experiment 05 with spatially varying friction and a separate work ledger.
// The dry run (steps == 0) reads both layers without changing either one.
#include <utility>

static inline double sq(double x) { return x*x; }

template<bool measure, bool free_wave>
static void advance(int n, double h, double dt, const double *gamma, int steps,
                    double *cur, double *old, double g, double *out) {
    const int plane = n*n, volume = n*plane;
    const double c = dt*dt/(h*h);
    double qloss = 0, work = 0, defect = 0, energy = 0, half = 0;
#ifdef BLOCK_SUMS
    double total_half = 0;
#endif
    for (int step = 0; step < (measure ? 1 : steps); ++step) {
        for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
#ifdef BLOCK_SUMS
            // The finest translating boxes sum millions of tiny tail terms.
            // Accumulate H by row before differencing it across translations.
            if constexpr (measure) half = 0;
#endif
            const int xm = i ? -plane : 0, xp = i+1 < n ? plane : 0;
            const int ym = j ? -n : 0, yp = j+1 < n ? n : 0;
            for (int k = 0; k < n; ++k) {
                const int zm = k ? -1 : 0, zp = k+1 < n ? 1 : 0;
                const int id = i*plane + j*n + k;
                const double a = .5*dt*gamma[id], inv = 1/(1+a);
                const double x = cur[id], y = cur[id+volume];
                const double r = cur[id+2*volume], s = cur[id+3*volume];
                const double deficit = 1-x*x-y*y, p = r*r+s*s;
                // Four times C D, for the mixed potential in the half-step balance.
                const double u = free_wave ? 0 : deficit-g*p;
                const double v = free_wave ? 0 : g*deficit-16*p;
                const double mu = 2-6*c+dt*dt*u, mv = 2-6*c+dt*dt*(v-1);
                double delta[4], diss = 0, ru = 0, rv = 0;
                if constexpr (measure) {
                    const double b = 1-sq(old[id])-sq(old[id+volume]);
                    const double t = sq(old[id+2*volume])+sq(old[id+3*volume]);
                    energy += .5*p+.25*(u*deficit-v*p);
                    half += .5*(r*old[id+2*volume]+s*old[id+3*volume])+.25*(u*b-v*t);
                }
                for (int d = free_wave ? 2 : 0; d < 4; ++d) {
                    const int m = id + d*volume;
                    const double *f = cur+m;
                    double *b = old+m;
                    const double sum = f[xm]+f[xp]+f[ym]+f[yp]+f[zm]+f[zp];
                    const double next = ((d < 2 ? mu : mv)*f[0]+c*sum-(1-a)*b[0])*inv;
                    delta[d] = next-b[0];
                    if constexpr (measure) {
                        energy += sq(delta[d])/(8*dt*dt);
                        half += sq(f[0]-b[0])/(2*dt*dt);
                        for (int offset : {xp, yp, zp}) {
                            const double grad = f[offset]-f[0];
                            energy += grad*grad/(2*h*h);
                            half += grad*(b[offset]-b[0])/(2*h*h);
                        }
                    } else {
                        diss += sq(delta[d]);
                        const double diff = sq(next-f[0])-sq(f[0]-b[0]);
                        if (d < 2) ru += diff;
                        else rv += diff;
                        b[0] = next;
                    }
                }
                if constexpr (!measure) {
                    qloss += gamma[id]*(r*delta[3]-s*delta[2]);
                    work += gamma[id]*diss;
                    defect -= u*ru+v*rv;
                }
            }
#ifdef BLOCK_SUMS
            if constexpr (measure) total_half += half;
#endif
        }
        std::swap(cur, old);
    }
    const double dv = h*h*h;
    if constexpr (measure) {
        out[0] = energy*dv;
#ifdef BLOCK_SUMS
        half = total_half;
#endif
        out[1] = half*dv;
    } else {
        out[0] += qloss*dv/2;
        out[1] += work*dv/(4*dt);
        out[2] += defect*dv/4;
    }
}

extern "C" void sponge(int n, double h, double dt, const double *gamma, int steps,
                       double *cur, double *old, double g, double *out, int linear) {
    auto call = linear ? (steps ? advance<false,true> : advance<true,true>)
                       : (steps ? advance<false,false> : advance<true,false>);
    call(n, h, dt, gamma, steps, cur, old, g, out);
}
