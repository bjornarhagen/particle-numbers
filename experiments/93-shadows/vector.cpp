// A periodic three-component field. Every detector is passive.
#include <algorithm>
#include <cmath>
#include <vector>

static constexpr double tau = 6.2831853071795864769;
static constexpr double root = .8660254037844386468;
static constexpr double tol = 1e-8;

struct V { double x,y,z; };
static inline V operator+(V a,V b) { return {a.x+b.x,a.y+b.y,a.z+b.z}; }
static inline V operator-(V a,V b) { return {a.x-b.x,a.y-b.y,a.z-b.z}; }
static inline V operator*(V a,double b) { return {a.x*b,a.y*b,a.z*b}; }
static inline double dot(V a,V b) { return a.x*b.x+a.y*b.y+a.z*b.z; }
static inline double sq(V a) { return dot(a,a); }
static inline V cross(V a,V b) {
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x};
}

struct P { double x,y; };
static inline double det(P a,P b) { return a.x*b.y-a.y*b.x; }
static inline double dot(P a,P b) { return a.x*b.x+a.y*b.y; }
static inline double sq(P a) { return dot(a,a); }
static inline double chord(P a,P b) {
    // Form the displacement first. Endpoint dot products can round
    // equal for nearly coincident vectors even when the chord is short.
    const P d={a.x-b.x,a.y-b.y};
    const double length=sq(d), numerator=dot(a,d);
    if (length==0 || numerator<=0) return sq(a);
    if (numerator>=length) return sq(b);
    const double t=numerator/length;
    return sq(P{a.x-t*d.x,a.y-t*d.y});
}
extern "C" int test_chord() {
    const P u={.9878865354729939,.15517793989857323};
    const P v={.9878865354729938,.15517793989857326};
    return std::abs(chord(u,v)-1.)<1e-14 && std::abs(chord(v,u)-1.)<1e-14
        && chord({1,2},{1,2})==5 && chord({0,0},{3,4})==0
        && chord({1,2},{-1,-2})==0 && chord({1,2},{2,4})==5
        && chord({-1,2},{1,2})==4;
}
static inline int rotation(P a,P b) {
    if (a.y<=0 && b.y>0 && det(a,b)>0) return 1;
    if (a.y>0 && b.y<=0 && det(a,b)<0) return -1;
    return 0;
}
static inline int triangle(P a,P b,P c) {
    const double p=det(a,b), q=det(b,c), r=det(c,a);
    if (p>0 && q>0 && r>0) return 1;
    if (p<0 && q<0 && r<0) return -1;
    return 0;
}
static inline P view(int j,V u) {
    return {j==0 ? u.x : .5*u.x+(j==1 ? -root : root)*u.z,u.y};
}
static inline double height(int j,V u) {
    return j==0 ? u.z : .5*u.z+(j==1 ? root : -root)*u.x;
}
// Signed solid angle between unit vectors. Subtractions in the
// numerator improve the evaluation for tiny triangles.
static inline double solid(V a,V b,V c) {
    return 2*std::atan2(dot(a,cross(b-a,c-a)),1+dot(a,b)+dot(a,c)+dot(b,c));
}
static inline double cap(int j,V a,V b) {
    // 1+height can suffer cancellation near the negative pole.
    const P u=view(j,a), v=view(j,b);
    const double x=height(j,a), y=height(j,b);
    const double l=x<0 ? sq(u)/(1-x) : 1+x, r=y<0 ? sq(v)/(1-y) : 1+y;
    return 2*std::atan2(det(u,v),l*r+dot(u,v));
}

static inline bool patch(int j,int t,int i,V A,V B,V C,V D,int& ac,int& bd,
                         bool& bad,double *record) {
    const P a=view(j,A), b=view(j,B), c=view(j,C), d=view(j,D);
    if (std::min({a.x,b.x,c.x,d.x})>tol || std::max({a.x,b.x,c.x,d.x})<-tol)
        return false;
    const double shortest=std::min({chord(a,b),chord(b,c),chord(c,d),
                                    chord(d,a),chord(a,c),chord(b,d)});
    const int l=triangle(a,b,c), r=triangle(a,c,d), p=triangle(a,b,d), q=triangle(b,c,d);
    bad=shortest<=tol*tol;
    if (!bad && !l && !r && !p && !q) return false;
    ac+=l+r;
    bd+=p+q;
    // When A separates the hull from zero, any pole in the hull has
    // the same signed height as A. Check this by interpolation in Python.
    const double row[]={double(t),double(i),double(j),double(bad),double(l),double(r),
                       double(p),double(q),double(height(j,A)>0 ? 1 : -1),
                       A.x,A.y,A.z,B.x,B.y,B.z,C.x,C.y,C.z,D.x,D.y,D.z};
    std::copy(row,row+21,record);
    return true;
}

extern "C" int shadow(int n,int steps,int stride,int odd,int capacity,int keep,
                      double h,double dt,double gamma,double mu,const V *initial,
                      const double *speed,const double *mode,double *history,
                      double *events,double *stats,double *frames) {
    std::vector<V> cur(initial,initial+n), old(cur), next(n), unit(n), prior(n);
    std::vector<V> recent[4];
    const double a=gamma*dt/2, b=dt*dt/(h*h);
    for (int i=0;i<n;++i) old[i].z=-dt*(1+a)*speed[i];
    int rows=0, count=0, snaps=0;
    int stop[]={-1,-1,-1}, previous[]={0,0,0}, mismatch=0;
    int hit=-1, distinct=-1, first=-1;
    double work=0, defect=0, start=0, error=0, charge=0, sweep=0;
    double margin=1e20, late=1e20, weak[14]={};

    auto snapshot = [&](int tick,const std::vector<V>& f) {
        if (!keep) return;
        double *out=frames+(1+3*n)*snaps++;
        *out++=tick;
        for (V u:f) { *out++=u.x; *out++=u.y; *out++=u.z; }
    };
    for (int t=0;t<=steps;++t) {
        int w[]={0,0,0}, ac[]={0,0,0}, bd[]={0,0,0};
        double edge[]={1e20,1e20,1e20};
        double half=0, loss=0, drift=0, spin=0, z0=0, z1=0, maxz=0, floor=1e20;
        for (int i=0;i<n;++i) {
            const int left=i ? i-1 : n-1, right=(i+1==n ? 0 : i+1);
            const V u=cur[i], v=cur[right], last=old[i];
            const double norm=sq(u), force=1-norm;
            const V lap=(cur[left]+v)-u*2.;
            const V accel={u.x*force,u.y*force,u.z*(force-mu)};
            const V up=(u*2.+lap*b+accel*(dt*dt)-last*(1-a))*(1/(1+a));
            next[i]=up;
            unit[i]=u*(1/std::sqrt(norm));
            half+=sq(u-last)/(2*dt*dt)+dot(v-u,old[right]-last)/(2*h*h)
                +.25*force*(1-sq(last))+.5*mu*u.z*last.z;
            loss+=sq(up-last);
            drift-=force*(sq(up-u)-sq(u-last));
            spin+=last.x*u.y-last.y*u.x;
            z0+=u.z;
            z1+=u.z*mode[i];
            maxz=std::max(maxz,std::abs(u.z));
            floor=std::min(floor,norm);
            for (int j=0;j<3;++j) {
                const P p=view(j,u), q=view(j,v);
                edge[j]=std::min(edge[j],chord(p,q));
                w[j]+=rotation(p,q);
            }
        }
        if (!std::isfinite(half+loss+drift) || floor<=0) return -2;
        half*=h;
        if (!t) start=half;
        error=std::max(error,std::abs(half+work-defect-start));
        charge=std::max(charge,std::abs(h*spin/dt));
        z0/=n;
        z1*=2./n;
        if (4*t>=3*steps) late=std::min(late,edge[0]);
        if (t) {
            double area=0.;
            for (int i=0;i<n;++i) {
                const int r=(i+1==n ? 0 : i+1);
                const V A=old[i], B=cur[i], C=cur[r], D=old[r];
                const V axis=prior[i];
                const double bound=std::min({dot(axis,A),dot(axis,B),dot(axis,C),dot(axis,D)});
                if (bound<margin) {
                    margin=bound;
                    const double worst[]={double(t),double(i),A.x,A.y,A.z,B.x,B.y,B.z,
                                          C.x,C.y,C.z,D.x,D.y,D.z};
                    std::copy(worst,worst+14,weak);
                }
                area+=solid(axis,unit[i],unit[r])+solid(axis,unit[r],prior[r]);
                // All three views share the same second coordinate.
                if (std::min({A.y,B.y,C.y,D.y})>tol || std::max({A.y,B.y,C.y,D.y})<-tol)
                    continue;
                for (int j=0;j<3;++j) {
                    if (stop[j]>=0) continue;
                    if (count>=capacity) return -1;
                    bool bad=false;
                    if (patch(j,t,i,A,B,C,D,ac[j],bd[j],bad,events+21*count)) ++count;
                    if (bad) stop[j]=t;
                }
            }
            sweep+=area/tau;
            for (int j=0;j<3;++j) {
                if (stop[j]<0 && (ac[j]!=w[j]-previous[j] || bd[j]!=w[j]-previous[j])) {
                    ++mismatch;
                    stop[j]=t;
                }
            }
        }
        bool different=false;
        for (int j=0;j<3;++j) {
            for (int k=0;k<j;++k)
                if (stop[j]<0 && stop[k]<0 && w[j]!=w[k] && edge[j]>.01 && edge[k]>.01)
                    different=true;
            previous[j]=w[j];
        }
        if (!t) snapshot(t,cur);
        if (first<0 && stop[0]<0 && ac[0]) {
            first=t;
            if (keep==2)
                for (int j=4;j>=2;--j) if (t>=j) snapshot(t-j,recent[(t-j)%4]);
            snapshot(t-1,old);
            snapshot(t,cur);
        }
        if (keep==2 && first<0) recent[t%4]=cur;
        if (keep==2 && first>=0 && first<t && t<=first+4) snapshot(t,cur);
        if (distinct<0 && different) { distinct=t; snapshot(t,cur); }
        if (hit<0 && std::abs(odd ? z1 : z0)>=.01) { hit=t; snapshot(t,cur); }
        if (keep==2 && t>0 && t<=128*(stride/4) && t%(stride/4)==0) snapshot(t,cur);
        if (t==steps) snapshot(t,cur);
        if (t%stride==0 || t==hit || t==first || t==distinct || t==steps ||
            t==stop[0] || t==stop[1] || t==stop[2]) {
            double caps[]={0,0,0};
            for (int i=0;i<n;++i) {
                const int r=(i+1==n ? 0 : i+1);
                for (int j=0;j<3;++j)
                    if (stop[j]<0) caps[j]+=cap(j,unit[i],unit[r]);
            }
            const double row[]={double(t),z0,z1,maxz,std::sqrt(floor),half,sweep,
                double(w[0]),double(w[1]),double(w[2]),
                std::sqrt(edge[0]),std::sqrt(edge[1]),std::sqrt(edge[2]),
                caps[0]/tau,caps[1]/tau,caps[2]/tau};
            std::copy(row,row+16,history+16*rows++);
        }
        if (t==steps) {
            const double row[]={double(rows),double(snaps),double(hit),double(distinct),double(first),
                double(stop[0]),double(stop[1]),double(stop[2]),double(mismatch),start,half,work,defect,
                error,charge,margin,std::sqrt(late)};
            std::copy(row,row+17,stats);
            std::copy(weak,weak+14,stats+17);
            return count;
        }
        work+=h*gamma*loss/(4*dt);
        defect+=.25*h*drift;
        old.swap(cur);
        cur.swap(next);
        prior.swap(unit);
    }
    return -3;
}
