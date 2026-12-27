// Use the same time step and charge and energy ledgers as 65.
#include "flux.cpp"

static constexpr double tau = 6.283185307179586;

static inline double potential(const double *x, int n) {
    const double d = 1-sq(x[0]), p = sq(x[n])+sq(x[2*n]);
    return .25*(d*d-9*d*p+16*p*p)+.5*p;
}

// Integrate stress into the left side of the face between j and k.
// Use equal endpoint indices for a reflecting wall.
static void face(int nr, int nz, int j, int k, double h, double dt,
                 const double *f, const double *next, double &load, double &u) {
    const int n = nr*nz;
    double sum = 0., pot = 0.;
    for (int i=0; i<nr; ++i) {
        const int l = i*nz+j, r = i*nz+k;
        const double area = tau*(i+.5)*h*h;
        pot += .5*area*(potential(f+l,n)+potential(f+r,n));
        double z = 0., rho = 0., t = 0.;
        for (int a=0; a<3*n; a+=n) {
            const int x = l+a, y = r+a;
            z += sq(f[x]-f[y]);
            if (i+1<nr) rho += (f[x+nz]-f[x])*(f[y+nz]-f[y]);
            t += (next[x]-f[x])*(next[y]-f[y]);
        }
        sum += .5*area*((rho*(i+1)/(i+.5)-z)/(h*h)-t/(dt*dt));
    }
    u = dt*pot;
    load += dt*sum+u;
}

// Sum potential-gradient times centered axial difference. Damping
// contains the previous and next time increments multiplied by that
// same centered difference. Group both terms for each time increment
// here, except the first and last, which have only one contribution.
static inline void bulk(int nr, int nz, double h, double dt, int step, int count,
                        const double *f, const double *b, const double *gamma,
                        double *out) {
    const int n = nr*nz;
    for (int i=0; i<nr; ++i) {
        const double area = tau*(i+.5)*h*h;
        for (int side=0; side<2; ++side) {
            double damp = 0., chain = 0.;
            const int start = i*nz+side*nz/2, end = start+nz/2;
            for (int j=start; j<end; ++j) {
                const int l = j-(j!=i*nz), r = j+(j!=i*nz+nz-1);
                const double u = f[j], x = f[n+j], y = f[2*n+j];
                const double du = step<count ? f[r]-f[l] : 0.;
                const double dx = step<count ? f[r+n]-f[l+n] : 0.;
                const double dy = step<count ? f[r+2*n]-f[l+2*n] : 0.;
                const double d = 1.-u*u, p = x*x+y*y;
                chain += (4.5*p-d)*u*du + (1.-4.5*d+16.*p)*(x*dx+y*dy);
                const double a = step ? b[r]-b[l] : 0.;
                const double c = step ? b[r+n]-b[l+n] : 0.;
                const double e = step ? b[r+2*n]-b[l+2*n] : 0.;
                damp += gamma[j]*((u-b[j])*(du+a)+(x-b[j+n])*(dx+c)+(y-b[j+2*n])*(dy+e));
            }
            out[9+side] += .25*area*damp;
            out[11+side] += .5*dt*area*chain;
        }
    }
}

extern "C" void momentum(int nr, int nz, double h, double dt, int steps, double *cur,
                         double *old, const double *gamma, double *out) {
    if (!steps) {
        flux(nr,nz,h,dt,0,cur,old,gamma,out);
        return;
    }
    for (int s=0; s<steps; ++s) {
        bulk(nr,nz,h,dt,s,steps,cur,old,gamma,out);
        flux(nr,nz,h,dt,1,cur,old,gamma,out);
        double left, mid, right;
        face(nr,nz,nz/2-1,nz/2,h,dt,cur,old,out[6],mid);
        face(nr,nz,0,0,h,dt,cur,old,out[7],left);
        face(nr,nz,nz-1,nz-1,h,dt,cur,old,out[8],right);
        // Leave only the discrete chain rule residual in these terms.
        out[11] -= mid-left;
        out[12] -= right-mid;
        std::swap(cur,old);
    }
    bulk(nr,nz,h,dt,steps,steps,cur,old,gamma,out);
}
