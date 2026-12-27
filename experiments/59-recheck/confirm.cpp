// A second, independent implementation of the planar wave and zero detector.
#include <algorithm>
#include <cmath>
#include <complex>

using C = std::complex<double>;
constexpr double sx=.31, sy=.17;

static double cross(C a,C b) { return a.real()*b.imag()-a.imag()*b.real(); }
static double dot(C a,C b) { return a.real()*b.real()+a.imag()*b.imag(); }

// Radial samples of f/r at half steps. Interpolate the even function
// through four surrounding samples, including those reflected through r=0.
static C factor(double x,double y,double v,int q,const double* g,double dr,C& velocity) {
    const double gamma = 1/std::sqrt(1-v*v);
    x *= gamma;
    const double r=std::hypot(x,y), u=r/dr-.5;
    const int j=int(std::floor(u));
    const double t=u-j;
    const auto sample = [&](int k){return g[k<0 ? -1-k : k];};
    const double a=sample(j-1), b=sample(j), c=sample(j+1), d=sample(j+2);
    const double m=(c-a)/2-(d-3*c+3*b-a)/6;
    const double p=(c-2*b+a)/2, s=(d-3*c+3*b-a)/6;
    const double value=b+t*(m+t*(p+t*s)), slope=(m+t*(2*p+3*t*s))/dr;
    const C z(x,q*y);
    velocity=-gamma*v*(value+z*(slope*x/r));
    return value*z;
}

static inline C accel(const C* a,int n,double w) {
    const C axial = a[-1]+a[1]+a[-n]+a[n];
    const C diagonal = a[-1-n]+a[1-n]+a[-1+n]+a[1+n];
    return w*(4.*axial+diagonal-20.*a[0])+(1-std::norm(a[0]))*a[0];
}

extern "C" void prepare(C* u,C* prev,int n,double h,double dt,int q,double left,double right,
                        double b,const double* g,double dr) {
    for (int i=0;i<n;i++) for(int j=0;j<n;j++) {
        const int k=i*n+j;
        const double x=(j-n/2+sx)*h, y=(i-n/2+sy)*h;
        C da,dc;
        const C a=factor(x+6,y-b/2,left,1,g,dr,da);
        const C c=factor(x-6,y+b/2,-right,q,g,dr,dc);
        u[k]=a*c;
        prev[k]=u[k]-dt*(a*dc+da*c);
        if (i==0 || j==0 || i==n-1 || j==n-1) prev[k]=u[k];
    }
    for(int i=1;i<n-1;i++) for(int j=1;j<n-1;j++) {
        const int k=i*n+j;
        prev[k]+=(.5*dt*dt)*accel(u+k,n,1/(6*h*h));
    }
}

extern "C" void propagate(const C* u,C* prev,int n,double h,double dt,int half) {
    // Discard only sites whose descendants lie outside all future probes.
    for (int i=n/2-half;i<=n/2+half;i++) for(int j=n/2-half;j<=n/2+half;j++) {
        const int k=i*n+j;
        prev[k]=2.*u[k]-prev[k]+(dt*dt)*accel(u+k,n,1/(6*h*h));
    }
}

// A convex combination of corners stays in the component intervals.
static double component(double a,double b,double c,double d) {
    return std::max({0.,std::min({a,b,c,d}),-std::max({a,b,c,d})});
}
static double bound(C a,C b,C c,C d) {
    double x=component(a.real(),b.real(),c.real(),d.real());
    double y=component(a.imag(),b.imag(),c.imag(),d.imag());
    return x*x+y*y;
}
static double volume(C a,C b,C c,C d,C e,C f,C g,C k) {
    const double x=std::max({0.,std::min({a.real(),b.real(),c.real(),d.real(),
                                         e.real(),f.real(),g.real(),k.real()}),
                               -std::max({a.real(),b.real(),c.real(),d.real(),
                                         e.real(),f.real(),g.real(),k.real()})});
    const double y=std::max({0.,std::min({a.imag(),b.imag(),c.imag(),d.imag(),
                                         e.imag(),f.imag(),g.imag(),k.imag()}),
                               -std::max({a.imag(),b.imag(),c.imag(),d.imag(),
                                         e.imag(),f.imag(),g.imag(),k.imag()})});
    return x*x+y*y;
}

struct Finder {
    double* output;
    int cap;
    int count=0, unknown=0;
    void cell(C a,C b,C c,C d,double x,double y,double h,int depth=0) {
        if (bound(a,b,c,d)>0) return;
        // The determinant of the bilinear map is affine. A strict sign at
        // all corners also makes the four straight edges a convex polygon.
        const double p=cross(b-a,d-a), q=cross(b-a,c-b);
        const double r=cross(c-d,c-b), s=cross(c-d,d-a);
        int charge = 0;
        if (std::min({p,q,r,s})>1e-12*h*h) charge=1;
        if (std::max({p,q,r,s})<-1e-12*h*h) charge=-1;
        if (!charge) {
            if (depth==6) { ++unknown; return; }
            C l=(a+b)*.5, t=(b+c)*.5, u=(c+d)*.5, v=(d+a)*.5, z=(l+u)*.5;
            double f=h/2;
            cell(a,l,z,v,x,y,f,depth+1);
            cell(l,b,t,z,x+f,y,f,depth+1);
            cell(z,t,c,u,x+f,y+f,f,depth+1);
            cell(v,z,u,d,x,y+f,f,depth+1);
            return;
        }
        const double margin=std::min({charge*cross(a,b),charge*cross(b,c),
                                       charge*cross(c,d),charge*cross(d,a)});
        if (margin<-1e-12*h*h) return;
        if (margin<=1e-12*h*h) { ++unknown; return; }
        // The winding test above gives existence. Newton's method only
        // locates the root of this bilinear patch for the distance tests.
        double u=.5,v=.5;
        const C A=b-a, B=d-a, D=c-b-d+a;
        for (int j=0;j<12;j++) {
            const C z=a+u*A+v*B+u*v*D;
            if (std::norm(z)<1e-28) break;
            const C dx=A+v*D, dy=B+u*D;
            const double det=cross(dx,dy);
            if (std::abs(det)<1e-18) break;
            u-=cross(z,dy)/det;
            v-=cross(dx,z)/det;
        }
        if (!(u>0 && u<1 && v>0 && v<1 && std::abs(a+u*A+v*B+u*v*D)<1e-10)) {
            ++unknown;
            return;
        }
        if (count<cap) {
            double* out=output+14*count;
            out[0]=x+h*u; out[1]=y+h*v; out[2]=charge;
            out[3]=x; out[4]=y; out[5]=h;
            out[6]=a.real(); out[7]=a.imag(); out[8]=b.real(); out[9]=b.imag();
            out[10]=c.real(); out[11]=c.imag(); out[12]=d.real(); out[13]=d.imag();
        }
        ++count;
    }
};

extern "C" void measure(const C* u,const C* prev,int n,double h,int width,int cap,
                        double* roots,double* out) {
    const int mid=n/2;
    double minimum=1e100, slab=1e100;
    Finder find{roots,cap};
    for (int i=-width;i<width;i++) for(int j=-width;j<width;j++) {
        const int k=(mid+i)*n+mid+j;
        const C a=u[k], b=u[k+1], c=u[k+n+1], d=u[k+n];
        if (!std::isfinite(std::norm(a)+std::norm(b)+std::norm(c)+std::norm(d))) {
            out[0]=-1;
            return;
        }
        const double floor=bound(a,b,c,d);
        minimum=std::min(minimum,floor);
        if (floor==0) {
            find.cell(a,b,c,d,(j+sx)*h,(i+sy)*h,h);
            slab=0;
        } else if (slab>0) {
            slab=std::min(slab,volume(a,b,c,d,prev[k],prev[k+1],prev[k+n+1],prev[k+n]));
        }
    }
    out[0]=std::sqrt(minimum); out[1]=std::sqrt(slab);
    out[2]=find.count; out[3]=find.unknown;
    for (int s=0;s<2;s++) {
        const int half=s ? width : width/4;
        int k=(mid-half)*n+mid-half;
        double angle=0, jump=0, edge=1e100, side=1e100;
        for (int step : {1,n,-1,-n}) for (int j=0;j<2*half;j++) {
            C a=u[k],b=u[k+step];
            const double theta=std::atan2(cross(a,b),dot(a,b));
            angle+=theta;
            jump=std::max(jump,std::abs(theta));
            edge=std::min(edge,bound(a,b,a,b));
            side=std::min(side,bound(a,b,prev[k],prev[k+step]));
            k+=step;
        }
        out[4+s*4]=angle/(2*std::acos(-1.));
        out[5+s*4]=jump;
        out[6+s*4]=std::sqrt(edge);
        out[7+s*4]=std::sqrt(side);
    }
}
