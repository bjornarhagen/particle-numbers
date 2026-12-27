// Cell-centred damped O(2) wave equation, free (Neumann) walls. No boundary wraps.
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
extern "C" void step3(int n, double h,double dt,double friction,int steps, double* cur,double* old,double bias){
    const int n2=n*n, n3=n2*n;
    const double a=dt*friction/2., scale=1./(1+a), c=dt*dt/(h*h);
    for(int l=0;l<steps;l++){
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int begin=i*n2+j*n;
            int u=(i>0?-n2:0),v=(i<n-1?n2:0),w=(j>0?-n:0),s=(j<n-1?n:0);
            for(int k=0;k<n;k++){
                const int id=begin+k;
                double x=cur[id],y=cur[id+n3];
                double m=2.-6.*c+dt*dt*(1.-x*x-y*y-bias);
                int before=(k>0?-1:0),after=(k<n-1?1:0);
                for(int d=0;d<=n3;d+=n3){
                    const double *p=cur+id+d;
                    old[id+d]=(m*p[0]+c*(p[u]+p[v]+p[w]+p[s]+p[before]+p[after])-(1-a)*old[id+d])*scale;
                    if(d==0)old[id]+=dt*dt*bias*scale;
                }
            }
        }
        swap(cur,old);
    }
}
// Intersect each tetrahedron with Re u = Im u = 0. Hits on triangles
// are identified by sorted vertex IDs. Returns one row per endpoint.
extern "C" int trace3(int n,const double *a,int cap,int *face,double *xyz){
    const int n2=n*n,n3=n*n2;const double *b=a+n3;
    int steps[3]={1,n,n2};
    int count=0;
    for(int i=0;i<n-1;i++)for(int j=0;j<n-1;j++)for(int k=0;k<n-1;k++){
        int l=i*n2+j*n+k;
        int offs[8]={l,l+1,l+n,l+n+1,l+n2,l+n2+1,l+n2+n,l+n2+n+1};
        int flags=0;
        for(int m:offs) flags|=(a[m]<0?1:2)|(b[m]<0?4:8);
        if(flags!=15)continue;
        for(int u=0;u<3;u++)for(int v=0;v<3;v++)if(u!=v){
            int vert[4]={l,l+steps[u],l+steps[u]+steps[v],l+n2+n+1};
            int start=count;
            for(int f=0;f<4;f++){
                int p=vert[f==0?1:0],q=vert[f<2?2:1],r=vert[f<3?3:2];
                double P=a[q]*b[r]-a[r]*b[q],Q=a[r]*b[p]-a[p]*b[r],R=a[p]*b[q]-a[q]*b[p];
                if(!((P>0&&Q>0&&R>0)||(P<0&&Q<0&&R<0)))continue;
                if(count==cap)return -1;
                int id=3*count++;face[id]=p;face[id+1]=q;face[id+2]=r;
                double sum=P+Q+R;
                for(int c=0;c<3;c++){
                    int d=steps[2-c];
                    xyz[id+c]=((p/d%n)*P+(q/d%n)*Q+(r/d%n)*R)/sum+.5;
                }
            }
            if(count-start!=0&&count-start!=2)return -2;
        }
    }
    return count;
}
