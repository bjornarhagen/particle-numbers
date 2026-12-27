/* Explicit centred, damped wave equation. Columns are Cartesian components.
   'seam' = +1 for joined, -1 for a half twist, 0 for free ends.
   The solver never evaluates an angle, winding or target charge. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
void evolve(int trials, int n, int d, double ds, double dt, double gamma, double penalty,
            int steps, int seam, const double *u, const double *velocity,
            const int *times, int ntimes, double *snapshots) {
    const double a=gamma*dt/2, c=dt*dt/(ds*ds), b=dt*dt;
    #pragma omp parallel for num_threads(4)
    for(int r=0;r<trials;r++){
        const int size=d*n;
        double *pool=calloc((size+2*d)*2,sizeof(double));
        if(!pool) abort();
        double *now=pool+d, *old=now+size+2*d;
        memcpy(now, u+(size_t)r*size, size*sizeof(double));
        int frame=0;
        for(int k=0;k<=steps;k++) {
            if(frame<ntimes && times[frame]==k) {
                memcpy(snapshots+((size_t)r*ntimes+frame)*size,now,size*sizeof(double));
                frame++;
            }
            if(k==steps) break;
            for(int j=0;j<d;j++) {
                now[j-d]=seam?seam*now[size-d+j]:now[j];
                now[size+j]=seam?seam*now[j]:now[size-d+j];
            }
            for(int i=0;i<size;i+=d){
                double mass=1.0;
                for(int j=0;j<d;j++) mass-=now[i+j]*now[i+j];
                for(int j=i;j<i+d;j++) {
                    const double f=c*(now[j-d]-2*now[j]+now[j+d])+b*(mass-((j-i)==2?penalty:0))*now[j];
                    if(k==0) old[j]=now[j]+dt*(1-a)*velocity[(size_t)r*size+j]+f/2;
                    else old[j]=(2*now[j]-(1-a)*old[j]+f)/(1+a);
                }
            }
            double *tmp=old; old=now; now=tmp;
        }
        free(pool);
    }
}
