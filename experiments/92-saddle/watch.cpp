// saddle.py substitutes the staged 72 source with 95's stable segment distances.
#include "ring.cpp"

extern "C" int watch(int n, double h, double dt, double gamma, int end, int cap,
                     int every, int frames, int derivs, int halfwidth, int spacing,
                     const double* speeds, double* winding, double* events,
                     double* metrics, Z* samples) {
    const double d=.5*dt*gamma, c=dt*dt/(h*h);
    const int size=(1+derivs)*n;
    std::vector<Z> cur(size), old(size), next(size);
    for (int j=0; j<size; ++j) {
        cur[j]=j<n ? 1. : 0.;
        old[j]=Z(cur[j].real(), -dt*(1+d)*speeds[j]);
    }
    double work=0., defect=0., initial=0., error=0., charge_peak=0.;
    int count=0;
    for (int t=0; t<=end; ++t) {
        int turns=0;
        double half=0., charge=0., loss=0., drift=0.;
        for (int i=0; i<n; ++i) {
            const int l=i ? i-1 : n-1, r=i+1<n ? i+1 : 0;
            const Z u=cur[i], v=cur[r], b=old[i];
            const double force=1-std::norm(u);
            const Z a=(2.*u+c*((v-u)+(cur[l]-u))+dt*dt*force*u-(1-d)*b)/(1+d);
            next[i]=a;
            if (u.imag()<=0 && v.imag()>0 && cross(u,v)>0) ++turns;
            if (u.imag()>0 && v.imag()<=0 && cross(u,v)<0) --turns;
            if (t) {
                if (count>=cap) return -1;
                count += patch(b,u,v,old[r],t,i,events+15*count);
            }
            charge += cross(b,u);
            half += std::norm(u-b)/(2*dt*dt)+dot(v-u,old[r]-b)/(2*h*h)
                    +.25*force*(1-std::norm(b));
            loss += std::norm(a-b);
            drift -= force*(std::norm(a-u)-std::norm(u-b));
        }
        if (!std::isfinite(half+loss+drift)) return -2;
        half *= h;
        if (!t) initial=half;
        error=std::max(error, std::abs(half+work-defect-initial));
        charge_peak=std::max(charge_peak,std::abs(h*charge/dt));
        winding[t]=turns;

        // Differentiate the update along independent launch directions.
        // No perturbation changes the central trajectory.
        if (t<every*frames) {
            for (int j=n; j<size; j+=n) {
                for (int i=0; i<n; ++i) {
                    const int l=i ? i-1 : n-1, r=i+1<n ? i+1 : 0;
                    const Z u=cur[i], z=cur[j+i];
                    const Z force=(1-std::norm(u))*z-2*dot(u,z)*u;
                    const Z laplace=(cur[j+r]-z)+(cur[j+l]-z);
                    next[j+i]=(2.*z+c*laplace+dt*dt*force-(1-d)*old[j+i])/(1+d);
                }
            }
            if (t%every==0) {
                const int width=2*halfwidth+1;
                for (int m=-halfwidth; m<=halfwidth; ++m) {
                    const int j=n/2+m*spacing;
                    samples[halfwidth+m]=cur[j];
                    samples[width+halfwidth+m]=(next[j]-old[j])/(2*dt);
                    for (int k=1; k<=derivs; ++k)
                        samples[(1+k)*width+halfwidth+m]=cur[n*k+j];
                }
                samples+=(2+derivs)*width;
            }
        }
        if (t==end) {
            const double result[] = {initial,half,work,defect,error,charge_peak};
            std::copy(result,result+6,metrics);
            break;
        }
        work += h*gamma*loss/(4*dt);
        defect += .25*h*drift;
        old.swap(cur);
        cur.swap(next);
    }
    return count;
}
