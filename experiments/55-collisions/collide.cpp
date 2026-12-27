// Undamped complex wave on a square. Real and imaginary parts are adjacent.
#include <algorithm>
#include <cmath>

struct V {
    double x, y;
    V operator+(V b) const { return {x+b.x, y+b.y}; }
    V operator-(V b) const { return {x-b.x, y-b.y}; }
    V operator*(double a) const { return {a*x, a*y}; }
    V operator*(V b) const { return {x*b.x-y*b.y, x*b.y+y*b.x}; }
    double square() const { return x*x+y*y; }
    double cross(V b) const { return x*b.y-y*b.x; }
    double dot(V b) const { return x*b.x+y*b.y; }
};

static V force(const V* p, int n, double h) {
    return ((p[-1]+p[1])+(p[-n]+p[n])-p[0]*4)*(1/(h*h))+p[0]*(1-p->square());
}

// Cubic interpolation of the stationary radial profile, with odd extension
// through the origin. Return the factor and its derivative in laboratory time.
static V vortex(double x, double y, double speed, int sign, const double* f, double dr, V& vel) {
    const double gamma = 1/std::sqrt(1-speed*speed);
    x *= gamma;
    const double r = std::sqrt(x*x+y*y);
    if (r < 1e-13) {
        vel = {-speed*gamma*f[1]/dr, 0};
        return {0, 0};
    }
    const int i = int(r/dr);
    const double t = r/dr-i;
    const double b = i ? (f[i+1]-f[i-1])/2 : f[1];
    const double m = (f[i+2]-f[i])/2;
    const double c = 3*(f[i+1]-f[i])-2*b-m;
    const double d = m+b-2*(f[i+1]-f[i]);
    const double ratio = (f[i]+t*(b+t*(c+t*d)))/r;
    const double deriv = (b+t*(2*c+3*t*d))/dr;
    V z{x, sign*y};
    vel = (V{ratio,0}+z*((deriv-ratio)*x/(r*r)))*(-speed*gamma);
    return z*ratio;
}

extern "C" void start(int n, double h, double dt, int sign, double v, double offset,
                      double angle, const double* f, double dr, V* now, V* old) {
    const double c = std::cos(angle), s = std::sin(angle);
    for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
        const int id = i*n+j;
        const double X = (j-n/2+.5)*h, Y = (i-n/2+.5)*h;
        const double x = c*X+s*Y, y = c*Y-s*X;
        if (!sign) {
            now[id] = old[id] = {1, 0};
            continue;
        }
        V a, b;
        const V left = vortex(x+6, y-offset/2, v, 1, f, dr, a);
        const V right = vortex(x-6, y+offset/2, -v, sign, f, dr, b);
        now[id] = left*right;
        old[id] = now[id]-(a*right+left*b)*dt;
        if (!i || !j || i==n-1 || j==n-1) old[id] = now[id];
    }
    for (int i=1; i<n-1; ++i) for (int j=1; j<n-1; ++j) {
        const int id = i*n+j;
        old[id] = old[id]+force(now+id,n,h)*(.5*dt*dt);
    }
}

// Compute only the causal predecessors of the requested final square.
extern "C" void advance(int n, double h, double dt, int half, const V* now, V* old) {
    const double a = dt*dt/(h*h);
    for (int i=n/2-half; i<n/2+half; ++i) {
        for (int j=n/2-half; j<n/2+half; ++j) {
            const int id = i*n+j;
            const V x = now[id];
            const V sum = (now[id-1]+now[id+1])+(now[id-n]+now[id+n]);
            old[id] = x*(2-4*a+dt*dt*(1-x.square()))+sum*a-old[id];
        }
    }
}

struct Hits {
    int count=0, ambiguous=0;
    double* data;
    int limit;

    void record(V center, double det) {
        if (count < limit) {
            double* row = data+3*count;
            row[0] = center.x;
            row[1] = center.y;
            row[2] = det>0 ? 1 : -1;
        }
        ++count;
    }

    void triangle(V a, V b, V c, V origin, V ab, V ac) {
        // The triangle vertices are ordered counterclockwise in space.
        double x = b.cross(c), y = c.cross(a), z = a.cross(b);
        if (std::min({x,y,z})<0 && std::max({x,y,z})>0) return;
        const double det = x+y+z;
        if (std::abs(det)<1e-15 || std::min({std::abs(x),std::abs(y),std::abs(z)})
                                    <= 1e-9*std::abs(det)) {
            ++ambiguous;
            return;
        }
        record(origin+ab*(y/det)+ac*(z/det),det);
    }

    void quad(V a, V b, V c, V d, V pos, V dx, V dy) {
        // A 45 degree launch can put a core on the common diagonal for
        // several steps. Count it once only if both orientations agree.
        const double p = (b-a).cross(c-a), q = (c-a).cross(d-a);
        if (a.dot(c)<0 && std::abs(a.cross(c))<=1e-9*std::max(std::abs(p),std::abs(q))) {
            const double t = a.dot(a-c)/(c-a).square();
            if (p*q<=0 || std::min(std::abs(p),std::abs(q))<=1e-15 ||
                std::abs(a.cross(c))>1e-8*std::min(std::abs(p),std::abs(q)) ||
                t<1e-8 || t>1-1e-8) ++ambiguous;
            else record(pos+(dx+dy)*t,p);
            return;
        }
        triangle(a,b,c,pos,dx,dx+dy);
        triangle(a,c,d,pos,dx+dy,dy);
    }
};

// Each component of a bilinear interpolant lies between its four corner
// values. The distance of that rectangle from zero is a conservative bound.
static double interval(double a, double b, double c, double d) {
    return std::max({0., std::min({a,b,c,d}), -std::max({a,b,c,d})});
}

static double both(double a,double b,double c,double d,double e,double f,double g,double k) {
    return std::max({0., std::min({a,b,c,d,e,f,g,k}), -std::max({a,b,c,d,e,f,g,k})});
}

extern "C" void inspect(int n, double h, double dt, int inner, int outer,
                        const V* now, const V* old, int cap, double* hits, double* out) {
    const int first = n/2-outer, last = n/2+outer-1;
    const int offsets[4] = {-n,n,-1,1};
    const auto velocity = [&](int id) {
        return (now[id]-old[id])*(1/dt)+force(now+id,n,h)*(.5*dt);
    };
    V midpoint{}, motion{};
    double minimum = 1e100, slab = 1e100;
    Hits one{0,0,hits,cap}, two{0,0,hits+3*cap,cap};
    std::fill(out,out+17,0.);
    for (int i=first; i<=last; ++i) for (int j=first; j<=last; ++j) {
        const int id = i*n+j;
        const V a = now[id], speed = velocity(id);
        if (!std::isfinite(a.square()+speed.square())) {
            out[8] = -1;
            return;
        }
        const int y = i-n/2, x = j-n/2;
        const int shell = std::max({x+1,-x,y+1,-y});
        if (shell == 1) {
            midpoint = midpoint+a*.25;
            motion = motion+speed*.25;
        }
        const double kinetic = .5*h*h*speed.square();
        const double diff = 1-a.square();
        const double potential = h*h*.25*diff*diff;
        double gradient = 0;
        for (int offset: offsets) gradient += .25*(now[id+offset]-a).square();
        for (int s=0; s<2; ++s) {
            const int radius = s ? outer : inner;
            if (shell > radius) continue;
            double* energy = out+4*s;
            energy[0] += kinetic;
            energy[1] += gradient;
            energy[2] += potential;
            if (shell == radius) {
                const bool faces[4] = {y==-radius,y+1==radius,x==-radius,x+1==radius};
                for (int k=0; k<4; ++k) if (faces[k]) {
                    const int other = id+offsets[k];
                    energy[3] -= .5*(speed+velocity(other)).dot(now[other]-a);
                }
            }
        }
        if (i == last || j == last) continue;
        const V b=now[id+1], c=now[id+n+1], d=now[id+n];
        const V bound{interval(a.x,b.x,c.x,d.x),interval(a.y,b.y,c.y,d.y)};
        minimum = std::min(minimum,bound.square());
        // Independent bound between this and the last saved time for
        // trilinear space-time interpolation. At t=0 the caller discards it.
        if (slab>0) {
            const V e=old[id], f=old[id+1], g=old[id+n+1], k=old[id+n];
            const V time_bound{both(a.x,b.x,c.x,d.x,e.x,f.x,g.x,k.x),
                               both(a.y,b.y,c.y,d.y,e.y,f.y,g.y,k.y)};
            slab = std::min(slab,time_bound.square());
        }
        if (bound.square()>0) continue;
        const V pos{(x+.5)*h,(y+.5)*h}, dx{h,0}, dy{0,h};
        one.quad(a,b,c,d,pos,dx,dy);
        two.quad(b,c,d,a,pos+dx,dy,dx*(-1));
    }
    out[8] = std::sqrt(minimum);
    out[9] = midpoint.x;
    out[10] = midpoint.y;
    out[11] = motion.x;
    out[12] = motion.y;
    out[13] = one.count;
    out[14] = two.count;
    out[15] = one.ambiguous+two.ambiguous;
    out[16] = std::sqrt(slab);
}
