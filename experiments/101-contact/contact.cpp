// Periodic centered update of 72. The two auxiliary means are passive.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

using Z = std::complex<double>;
static double dot(Z a, Z b) { return a.real()*b.real() + a.imag()*b.imag(); }
static double cross(Z a, Z b) { return a.real()*b.imag() - a.imag()*b.real(); }

extern "C" int contact(int n, int probes, const int *ticks, int linear,
                      double h, double dt, double gamma,
                      const double *speed, double *out) {
    const double c=dt*dt/(h*h), d=.5*gamma*dt;
    std::vector<Z> cur(n,1.), old(n), next(n);
    for (int i=0; i<n; ++i) old[i]=Z(1., -dt*(1+d)*speed[i]);
    double initial=0., work=0., defect=0., error=0., charge_peak=0.;
    double direct=0., radial=0., prevdirect=0., prevradial=0.;
    int probe=0;
    for (int t=0; t<=ticks[probes-1]; ++t) {
        double half=0., loss=0., drift=0., charge=0., cube=0., real=0.;
        for (int i=0; i<n; ++i) {
            const int l=i ? i-1 : n-1, r=i+1<n ? i+1 : 0;
            const Z u=cur[i], v=cur[r], b=old[i];
            const double force=linear ? 0. : 1.-std::norm(u);
            const Z a=(2.*u+c*((v-u)+(cur[l]-u))+dt*dt*force*u-(1.-d)*b)/(1.+d);
            next[i]=a;
            const double x=u.real()-1., y=u.imag();
            cube -= y*y*y;
            real -= x*(2.+x)*y;
            charge += cross(b,u);
            half += std::norm(u-b)/(2*dt*dt) + dot(v-u,old[r]-b)/(2*h*h)
                    + .25*force*(1.-std::norm(b));
            loss += std::norm(a-b);
            drift -= force*(std::norm(a-u)-std::norm(u-b));
        }
        if (!std::isfinite(half+loss+drift+charge+direct+radial)) return -1;
        half *= h;
        if (!t) initial=half;
        error=std::max(error,std::abs(half+work-defect-initial));
        charge_peak=std::max(charge_peak,std::abs(h*charge/dt));
        if (t==ticks[probe]) {
            double sum=0., correction=0.;
            for (Z u:cur) {
                const double term=u.imag()-correction, value=sum+term;
                correction=(value-sum)-term;
                sum=value;
            }
            *out++=sum/n;
            *out++=direct;
            *out++=radial;
            ++probe;
        }
        // Spatial Laplacian sums to zero. The initial mean speed is zero.
        if (!linear) {
            const double a=(2.*direct+dt*dt*cube/n-(1.-d)*prevdirect)/(1.+d);
            const double b=(2.*radial+dt*dt*real/n-(1.-d)*prevradial)/(1.+d);
            prevdirect=direct; direct=a;
            prevradial=radial; radial=b;
        }
        work += h*gamma*loss/(4*dt);
        defect += .25*h*drift;
        old.swap(cur);
        cur.swap(next);
    }
    *out++=error;
    *out++=charge_peak;
    return probe==probes ? 0 : -2;
}
