// Reuse the reflection, finite difference, kick and drift operators from 47.
#include "independent.cpp"

extern "C" int record(int n, int samples, int stride, double h, double dt,
                      double gap, double speed, int packet, const double* stages,
                      const double* stencil, double* series, double* meetings) {
    std::vector<double> field(n+8,-1.), momentum(n);
    double *u=field.data()+4, *p=momentum.data();
    const double gamma=1/std::sqrt(1-speed*speed);
    const double omega=std::sqrt(13.);
    for (int i=0; i<n; ++i) {
        if (packet) {
            const double z=i*h-8, a=.15*std::exp(-z*z/2.25);
            const double envelope=-2.*z*a/2.25;
            u[i]=-1.+a*std::cos(3.*z);
            p[i]=omega*a*std::sin(3.*z)-(3./omega)*envelope*std::cos(3.*z);
        } else {
            const double left=std::tanh((i*h+gap)*gamma);
            const double right=std::tanh((i*h-gap)*gamma);
            u[i]=left-right-1;
            p[i]=-speed*gamma*(2-left*left-right*right);
        }
    }
    const double factor=1/(5040*h*h);
    const int inner=int(std::lround(14/h)), outer=int(std::lround(18/h));
    auto snapshot = [&](double* row) {
        mirror(u);
        row[0]=u[0];
        double total=0;
        for (int i=0; i<n; ++i) {
            const double f=1-u[i]*u[i];
            const double e=p[i]*p[i]+f*f-(u[i]+1)*second(u+i,factor,stencil);
            total+=(i ? 1. : .5)*e;
        }
        row[1]=h*total;
        // Positive half-line energy outside each station. Sum from the
        // vacuum boundary inward, counting the cut point with half weight.
        double prefix=0, largest=-1.;
        for (int i=n-1; i>=inner; --i) {
            const double slope=(u[i+1]-u[i])/h;
            const double f=1-u[i]*u[i];
            const double local=p[i]*p[i]+f*f;
            prefix+=slope*slope+local;
            largest=std::max(largest,u[i]);
            if (i==inner || i==outer) {
                const int j=(i==inner ? 2 : 5);
                row[j]=.5*h*(prefix-.5*local);
                row[j+1]=-p[i]*(u[i+1]-u[i-1])/(2*h);
                row[j+2]=largest;
            }
        }
    };
    snapshot(series);
    bool armed=true;
    int hits=0;
    for (int j=1; j<=(samples-1)*stride; ++j) {
        const double prior=u[0];
        drift(n,u,p,.5*dt*stages[0]);
        for (int m=0; m<7; ++m) {
            mirror(u);
            kick(n,u,p,dt*stages[m],factor,stencil);
            drift(n,u,p,.5*dt*(stages[m]+(m<6 ? stages[m+1] : 0.)));
        }
        if (armed && prior>0 && u[0]<=0) {
            meetings[hits++]=dt*(j-1+prior/(prior-u[0]));
            armed=false;
        }
        if (u[0]>.5) armed=true;
        if (j%stride==0) snapshot(series+8*(j/stride));
    }
    return hits;
}
