// The Cartesian launch grid of 24 with the centered friction balance of 15.
#include <algorithm>
#include <utility>

extern "C" double damped(int n, double h, double dt, int steps,
                         const double* __restrict gamma,
                         double* __restrict cur, double* __restrict old) {
    const int plane=n*n, size=n*n*n;
    const double r=dt*dt/(h*h);
    double loss=0;
    for (int step=0; step<steps; ++step) {
        for (int i=1; i<n-1; ++i) for (int j=1; j<n-1; ++j) {
            const int at=i*plane+j*n;
            const double *a=cur+at, *b=a+size, *c=b+size;
            double *u=old+at, *v=u+size, *w=v+size;
            double charge=0;
            for (int k=1; k<n-1; ++k) {
                const double d=1-a[k]*a[k], p=b[k]*b[k]+c[k]*c[k];
                const double fa=d-4.5*p, fb=4.5*d-1-16*p;
                const double g=gamma[at+k]*dt/2, inv=1/(1+g);
                auto next = [=](const double *s, double previous, double force) {
                    const double lap=(s[k-1]-s[k])+(s[k+1]-s[k])+(s[k-n]-s[k])
                                    +(s[k+n]-s[k])+(s[k-plane]-s[k])+(s[k+plane]-s[k]);
                    return ((2*s[k]-(1-g)*previous)+r*lap+dt*dt*force*s[k])*inv;
                };
                const double x=next(b,v[k],fb), y=next(c,w[k],fb);
                charge += g*(b[k]*(y-w[k])-c[k]*(x-v[k]));
                u[k]=next(a,u[k],fa);
                v[k]=x;
                w[k]=y;
            }
            loss+=charge;
        }
        std::swap(cur,old);
    }
    return loss*h*h*h/dt;
}
