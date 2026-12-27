// Passive spatial averages of the same centered damped update used in 72.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

using Z = std::complex<double>;
static double dot(Z a,Z b) { return a.real()*b.real()+a.imag()*b.imag(); }
static double cross(Z a,Z b) { return a.real()*b.imag()-a.imag()*b.real(); }

extern "C" int means(int runs, int n, int q, double h, double gamma,
                     const double* speed, const int* linear, double* readings) {
    const double dt=1./(4*q), c=dt*dt/(h*h), d=.5*gamma*dt;
    std::vector<Z> cur(n),old(n),next(n);
    for (int k=0; k<runs; ++k) {
        for (int j=0; j<n; ++j) {
            cur[j]=1.;
            old[j]=Z(1.,-dt*(1+d)*speed[j]);
        }
        double work=0., defect=0., initial=0., error=0., charge_peak=0.;
        for (int t=0; t<=8*q; ++t) {
            double half=0., loss=0., drift=0., charge=0.;
            for (int j=0; j<n; ++j) {
                const int l=j ? j-1 : n-1, r=j+1<n ? j+1 : 0;
                const Z u=cur[j],v=cur[r],b=old[j];
                const double force=linear[k] ? 0. : 1.-std::norm(u);
                const Z a=(2.*u+c*((v-u)+(cur[l]-u))+dt*dt*force*u-(1-d)*b)/(1+d);
                next[j]=a;
                charge += cross(b,u);
                half += std::norm(u-b)/(2*dt*dt)+dot(v-u,old[r]-b)/(2*h*h)
                        +.25*force*(1-std::norm(b));
                loss += std::norm(a-b);
                drift -= force*(std::norm(a-u)-std::norm(u-b));
            }
            if (!std::isfinite(half+loss+drift+charge)) return -1;
            half *= h;
            if (!t) initial=half;
            error=std::max(error,std::abs(half+work-defect-initial));
            charge_peak=std::max(charge_peak,std::abs(h*charge/dt));
            if (t==q || t==4*q || t==8*q) {
                double sum=0., correction=0., plain=0.;
                for (Z u:cur) {
                    plain += u.imag();
                    const double term=u.imag()-correction, value=sum+term;
                    correction=(value-sum)-term;
                    sum=value;
                }
                *readings++=sum/n;
                if (t==8*q) *readings++=plain/n;
            }
            work += h*gamma*loss/(4*dt);
            defect += .25*h*drift;
            old.swap(cur);
            cur.swap(next);
        }
        *readings++=error;
        *readings++=charge_peak;
        speed += n;
    }
    return 0;
}
