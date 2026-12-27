// Head-on collisions. Spatial reflection halves the domain.
// Sixth-order second derivative and a time-symmetric fourth-order split.
#include <algorithm>
#include <cmath>
#include <vector>

static inline double sq(double x) { return x*x; }

struct Line {
    int n;
    double h, dt, scale;
    std::vector<double> u_buf, p_buf;
    double *u, *p;
    Line(int end, double dx, double step, double v, double x0)
        : n(end), h(dx), dt(step), scale(1/(180*h*h)),
          u_buf(n+6,-1), p_buf(n+6), u(u_buf.data()+3), p(p_buf.data()+3) {
        double gamma = 1/std::sqrt(1-v*v);
        for (int j=0; j<n; ++j) {
            double a=std::tanh(gamma*(j*h+x0)), b=std::tanh(gamma*(j*h-x0));
            u[j]=a-b-1;
            p[j]=-v*gamma*(2-a*a-b*b);
        }
    }
    void reflect() {
        for (int j=1; j<=3; ++j) u[-j]=u[j];
    }
    double lap(int j) const {
        return scale*(2*(u[j+3]+u[j-3])-27*(u[j+2]+u[j-2])
                     +270*(u[j+1]+u[j-1])-490*u[j]);
    }
    void kick(double time) {
        reflect();
        for (int j=0; j<n; ++j)
            p[j] += time*(lap(j)+2*u[j]*(1-u[j]*u[j]));
    }
    void drift(double time) {
        for (int j=0; j<n; ++j) u[j] += time*p[j];
    }
    void step() {
        // Compose three symmetric drift-kick-drift steps. 2a+b=1 and 2a³+b³=0.
        const double a=1/(2-std::cbrt(2.)), b=1-2*a;
        drift(.5*a*dt);
        kick(a*dt);
        drift(.5*(a+b)*dt);
        kick(b*dt);
        drift(.5*(a+b)*dt);
        kick(a*dt);
        drift(.5*a*dt);
    }
    double energy() {
        reflect();
        double value=0;
        for (int j=0; j<n; ++j) {
            double e=sq(p[j]) + sq(1-u[j]*u[j]) - (u[j]+1)*lap(j);
            value += j==0 ? .5*e : e;
        }
        return h*value;
    }
};

// Record each downward passage through zero after the middle has recovered.
// Require an outgoing zero to pass x=4,5,6 in order after a collision.
extern "C" void collide(int n, double h, double dt, double v, double x0,
                        int steps, double* out, int stride, double* samples) {
    Line field(n,h,dt,v,x0);
    int indices[3]={int(std::lround(4/h)),int(std::lround(5/h)),int(std::lround(6/h))};
    const double start=field.energy();
    double *u=field.u;
    int count=0, reached=0;
    bool ready=true;
    int j=0;
    double error=0;
    // Save 0 ≤ x ≤ 14 at spacing 1/4 in selected examples.
    int pitch=int(std::lround(.25/h));
    auto record = [&](int j) {
        for (int k=0; k<=56; ++k) samples[57*(j/stride)+k]=u[k*pitch];
    };
    if (stride) record(0);
    for (; j<steps; ) {
        double center=u[0];
        const int ix=indices[reached];
        double prior=u[ix];
        field.step();
        ++j;
        if (stride && j%stride==0) record(j);
        if (ready && center>0 && u[0]<=0) {
            if (count<5) out[4+count]=(j-1+center/(center-u[0]))*dt;
            ++count;
            ready=false;
            reached=0;
            out[9]=out[10]=out[11]=0;
        }
        if (u[0]>.5) ready=true;
        if (j%100==0) error=std::max(error,std::abs(field.energy()/start-1));
        if (count && ready && ix==indices[reached] && prior<0 && u[ix]>=0) {
            out[9+reached]=(j-1+prior/(prior-u[ix]))*dt;
            if (++reached==3) break;
        }
    }
    out[0]=count;
    out[1]=reached;
    out[2]=start;
    out[3]=std::max(error,std::abs(field.energy()/start-1));
    out[12]=j*dt;
    out[13]=u[0];
}
