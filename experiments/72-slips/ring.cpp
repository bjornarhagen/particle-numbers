// Autonomous damped field. All winding and event readings are passive.
#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

using Z = std::complex<double>;
static double dot(Z a, Z b) { return a.real()*b.real()+a.imag()*b.imag(); }
static double cross(Z a, Z b) { return a.real()*b.imag()-a.imag()*b.real(); }

static double chord2(Z a, Z b) {
    const double ends = std::min(std::norm(a), std::norm(b));
    if (dot(a,b) >= ends) return ends;
    const double det = cross(a,b);
    return det*det/std::norm(a-b);
}

static int triangle(Z a, Z b, Z c) {
    const double x=cross(a,b), y=cross(b,c), z=cross(c,a);
    if (x>0 && y>0 && z>0) return 1;
    if (x<0 && y<0 && z<0) return -1;
    return 0;
}

static int patch(Z a, Z b, Z c, Z d, int tick, int j, double* out) {
    // A convex combination cannot reach zero if all real or imaginary
    // parts are bounded away from it with the same sign.
    if (std::min({a.real(),b.real(),c.real(),d.real()}) > 1e-8 ||
        std::max({a.real(),b.real(),c.real(),d.real()}) < -1e-8 ||
        std::min({a.imag(),b.imag(),c.imag(),d.imag()}) > 1e-8 ||
        std::max({a.imag(),b.imag(),c.imag(),d.imag()}) < -1e-8) return 0;
    const double floor = std::min({chord2(a,b),chord2(b,c),chord2(c,d),
                                   chord2(d,a),chord2(a,c),chord2(b,d)});
    const int ac1=triangle(a,b,c), ac2=triangle(a,c,d);
    const int bd1=triangle(b,c,d), bd2=triangle(b,d,a);
    if (floor>1e-16 && !ac1 && !ac2 && !bd1 && !bd2) return 0;
    const double data[] = {double(tick),double(j),double(ac1),double(ac2),
                           double(bd1),double(bd2),double(floor<=1e-16),
                           a.real(),a.imag(),b.real(),b.imag(),c.real(),c.imag(),d.real(),d.imag()};
    std::copy(data, data+15, out);
    return 1;
}

extern "C" int ring(int n, double h, double dt, double gamma, int end, int early,
                    int stride, int cap, const double* speed, double* log, double* events,
                    double* metrics, Z* field, Z* velocity) {
    const double d=.5*dt*gamma, c=dt*dt/(h*h);
    std::vector<Z> cur(n, 1.), old(n), next(n);
    for (int i=0; i<n; ++i) old[i]=Z(1., -dt*(1+d)*speed[i]);
    double work=0., defect=0., initial=0., max_error=0., max_charge=0.;
    double late_dip=1e100, late_edge=1e100;
    int count=0;
    for (int t=0; t<=end; ++t) {
        int winding=0;
        double dip=1e100, floor=1e100, half=0., charge=0., loss=0., drift=0.;
        for (int i=0; i<n; ++i) {
            const int l=i ? i-1 : n-1, r=i+1<n ? i+1 : 0;
            const Z u=cur[i], v=cur[r], b=old[i];
            const double density=std::norm(u), force=1-density;
            const Z a=(2.*u+c*((v-u)+(cur[l]-u))+dt*dt*force*u-(1-d)*b)/(1+d);
            next[i]=a;
            if (std::abs((i+.375)*h-32)<=12) dip=std::min(dip,density);
            floor=std::min(floor,chord2(u,v));
            if (u.imag()<=0 && v.imag()>0 && cross(u,v)>0) ++winding;
            if (u.imag()>0 && v.imag()<=0 && cross(u,v)<0) --winding;
            if (t) {
                if (count>=cap) return -1;
                count += patch(b,u,v,old[r],t,i,events+15*count);
            }
            charge += cross(b,u);
            half += std::norm(u-b)/(2*dt*dt)+dot(v-u,old[r]-b)/(2*h*h)
                    +.25*force*(1-std::norm(b));
            loss += std::norm(a-b);
            drift -= force*(std::norm(a-u)-std::norm(u-b));
            if (t==end) {
                field[i]=u;
                velocity[i]=(a-b)/(2*dt);
            }
        }
        if (!std::isfinite(half+loss+drift)) return -2;
        half *= h;
        if (!t) initial=half;
        max_error=std::max(max_error, std::abs(half+work-defect-initial));
        max_charge=std::max(max_charge,std::abs(h*charge/dt));
        if (t>=early) {
            late_dip=std::min(late_dip,dip);
            late_edge=std::min(late_edge,floor);
        }
        if (t<=early || t%stride==0) {
            *log++=t; *log++=std::sqrt(dip); *log++=std::sqrt(floor); *log++=winding;
        }
        if (t==end) {
            const double result[] = {initial,half,work,defect,max_error,max_charge,
                                     std::sqrt(late_dip),std::sqrt(late_edge)};
            std::copy(result,result+8,metrics);
            break;
        }
        work += h*gamma*loss/(4*dt);
        defect += .25*h*drift;
        old.swap(cur);
        cur.swap(next);
    }
    return count;
}
