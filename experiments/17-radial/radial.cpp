// Real u and complex v. The stored fields are r*(u-1) and r*v.
// Both endpoints stay at zero in these variables.
#include <utility>

extern "C" void radial(int n, double h, double dt, int steps, const double *gamma,
                       double *cur, double *old, double *removed) {
    const double c = dt*dt/(h*h);
    double loss = 0;
    for (int step = 0; step < steps; ++step) {
        for (int i = 1; i < n-1; ++i) {
            const double a = gamma[i]*dt/2, inv = 1/(1+a);
            const double r = i*h;
            const double u = 1+cur[i]/r;
            const double x = cur[i+n], y = cur[i+2*n];
            const double p = (x*x+y*y)/(r*r), d = 1-u*u;
            const double fv = 4.5*d-1-16*p;
            const double before = x*old[i+2*n]-y*old[i+n];
            for (int j = 0; j < 3; ++j) {
                const int k = j*n+i;
                const double force = j == 0 ? (d-4.5*p)*(r+cur[i]) : fv*cur[k];
                const double lap = (cur[k+1]-cur[k])+(cur[k-1]-cur[k]);
                old[k] = (2*cur[k]-(1-a)*old[k]+c*lap+dt*dt*force)*inv;
            }
            loss += .5*gamma[i]*(x*old[i+2*n]-y*old[i+n]-before);
        }
        std::swap(cur, old);
    }
    *removed += loss;
}
