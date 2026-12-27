// Real phi^4 on the positive half-line. The origin is a reflection plane.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace {
void mirror(double* u) {
    for (int i=1; i<=4; ++i) u[-i]=u[i];
}

inline double second(const double* u, double factor, const double* s) {
    const double a=(u[-1]-u[0])+(u[1]-u[0]);
    const double b=(u[-2]-u[0])+(u[2]-u[0]);
    const double c=(u[-3]-u[0])+(u[3]-u[0]);
    const double d=(u[-4]-u[0])+(u[4]-u[0]);
    return factor*(s[0]*a+s[1]*b+s[2]*c+s[3]*d);
}

void kick(int n, const double* __restrict u, double* __restrict p,
          double step, double factor, const double* s) {
    for (int i=0; i<n; ++i)
        p[i]+=step*(second(u+i,factor,s)+2*u[i]*(1-u[i]*u[i]));
}

void drift(int n, double* __restrict u, const double* __restrict p, double step) {
    for (int i=0; i<n; ++i) u[i]+=step*p[i];
}
}

extern "C" void escape(int n, int cutoff, int steps, double h, double dt,
                       double gap, double speed, const double* stages,
                       const double* stencil, double* out) {
    std::vector<double> storage(n+8,-1.), momentum(n);
    double *u=storage.data()+4, *p=momentum.data();
    const double gamma=1/std::sqrt(1-speed*speed);
    for (int i=0; i<n; ++i) {
        const double left=std::tanh((i*h+gap)*gamma);
        const double right=std::tanh((i*h-gap)*gamma);
        u[i]=left-right-1;
        p[i]=-speed*gamma*(2-left*left-right*right);
    }
    const double factor=1/(5040*h*h);
    auto energy = [&]() {
        mirror(u);
        double total=0;
        for (int i=0; i<n; ++i) {
            const double v=1-u[i]*u[i];
            const double e=p[i]*p[i]+v*v-(u[i]+1)*second(u+i,factor,stencil);
            total+=(i ? 1. : .5)*e;
        }
        return total*h;
    };
    out[0]=energy();
    const int detector[4]={int(std::lround(4/h)),int(std::lround(5/h)),
                           int(std::lround(6/h)),int(std::lround(12/h))};
    int hits=0, reached=0;
    bool armed=true;
    std::array<double,4> crossing{};
    for (int j=1; j<=steps; ++j) {
        const double middle=u[0];
        const int index=reached<4 ? detector[reached] : 0;
        const double prior=u[index];
        // Seven symmetric drift-kick-drift substeps with adjacent drifts merged.
        drift(n,u,p,.5*dt*stages[0]);
        for (int m=0; m<7; ++m) {
            mirror(u);
            kick(n,u,p,dt*stages[m],factor,stencil);
            drift(n,u,p,.5*dt*(stages[m]+(m<6 ? stages[m+1] : 0.)));
        }
        if (armed && middle>0 && u[0]<=0) {
            ++hits;
            reached=0;
            armed=false;
            if (out[8] && !out[10]) out[10]=dt*(j-1+middle/(middle-u[0]));
        }
        if (u[0]>.5) armed=true;
        if (hits && armed && reached<4 && prior<0 && u[index]>=0) {
            crossing[reached++]=dt*(j-1+prior/(prior-u[index]));
            if (reached==3) {
                ++out[14];
                if (!out[8]) {
                    out[5]=hits;
                    for (int m=0; m<3; ++m) out[6+m]=crossing[m];
                }
                if (j>cutoff && !out[12]) {
                    out[11]=hits;
                    out[12]=crossing[2];
                }
            }
            if (reached==4) {
                ++out[15];
                if (hits==out[5]) out[9]=crossing[3];
                if (hits==out[11]) out[13]=crossing[3];
            }
        }
        if (j==cutoff) {
            out[2]=hits;
            out[3]=out[8] ? out[5] : 0;
        }
        if (j%100==0 || j==steps) {
            const double change=std::abs(energy()/out[0]-1);
            if (!std::isfinite(change)) {
                out[1]=change;
                return;
            }
            out[1]=std::max(out[1],change);
        }
    }
    out[4]=hits;
}
