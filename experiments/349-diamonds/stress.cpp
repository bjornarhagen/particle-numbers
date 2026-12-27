// Cell diagnostics for 349. The caller supplies the numerical maps.
#include "solver.hpp"
using namespace wave;

namespace {
I l1(const vector<Z>& a) {
    I v=0;
    for (Z z:a) v=add(v,z.one());
    return v;
}

// Sum (a*a*a)[k] for k >= a.size(). Scale by 1/4 before products.
I tail(vector<I> a) {
    int n=int(a.size());
    vector<I> suffix(n+1);
    for (int i=n-1;i>=0;--i) {
        a[i]/=4;
        suffix[i]=add(suffix[i+1],a[i]);
    }
    assert(suffix[0]<=4*S);
    I v=0;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j)
        v=add(v,mul(mul(a[i],a[j]),suffix[std::max(0,n-i-j)]));
    return times(64,v);
}
struct Loss {
    I E=0,T=0,U=0,H=0,B0=0,B1=0,B2=0;
};
void spectral(Loss& stat,const Field& w) {
    int p=w.rows-1,q=w.cols-1;
    vector<I> a(p+1),b(q+1);
    for (int i=0;i<=p;++i) for (int j=0;j<=q;++j) {
        I c=w(i,j).one();
        a[i]=add(a[i],c);
        b[j]=add(b[j],c);
        stat.H=add(stat.H,add(times(c/(p*p),i*i),times(c/(q*q),j*j)));
    }
    stat.T=times(2,add(tail(a),tail(b)));
}
Loss measure(const Field& w,const Grid& p,const Grid& q,
             const Params& t,const Launch* input) {
    Loss stat;
    Field s=derivative(w,p,true), r=derivative(w,q,false);
    Field sr=derivative(s,q,false);
    for (size_t k=0;k<w.data.size();++k) {
        Z z=w.data[k];
        I size=z.sq();
        stat.U=std::max(stat.U,size);
        assert(size>=0 && size<=64*S);
        Z resid=sr.data[k]+(s.data[k]+r.data[k]).scale(t.d)
                    -z.scale(mul(4*t.c,(S-size)/4));
        stat.E=std::max(stat.E,resid.one());
    }
    stat.E=times(2*std::max(p.p,q.p),stat.E);
    Field modes=coeff(w,p,q);
    spectral(stat,modes);
    if (input) {
        assert(p.p==q.p);
        for (int i=0;i<w.rows;++i) assert(w(i,p.p-i)==unit);
        auto x=diagonal(modes);
        x[0]=x[0]-unit;
        stat.B0=l1(x);
        auto ds=diagonal(coeff(s,p,q)),dr=diagonal(coeff(r,p,q));
        for (size_t i=0;i<ds.size();++i) {
            Z velocity{};
            if (i<input->velocity.size()) velocity.y=input->velocity[i];
            stat.B1=add(stat.B1,(ds[i]+dr[i]-velocity).one());
            stat.B2=add(stat.B2,(ds[i]-dr[i]).one());
        }
    }
    return stat;
}

struct Layer {
    int count=0,nodes=0,ie=0,it=0;
    I change=0;
    Loss worst;
    void include(int j,const Trial& trial,const Loss& cost) {
        nodes+=int(trial.w.data.size());
        count=std::max(count,trial.count);
        change=std::max(change,trial.change);
        if (cost.E>worst.E) ie=j;
        if (cost.T>worst.T) it=j;
        worst.E=std::max(worst.E,cost.E);
        worst.T=std::max(worst.T,cost.T);
        worst.U=std::max(worst.U,cost.U);
        worst.H=std::max(worst.H,cost.H);
        worst.B0=std::max(worst.B0,cost.B0);
        worst.B1=std::max(worst.B1,cost.B1);
        worst.B2=std::max(worst.B2,cost.B2);
    }
    void report(int m,int d,int n) const {
        std::cout<<"L "<<m<<" "<<d<<" "<<n<<" "<<nodes<<" "<<count;
        for (I v:{change,worst.E,worst.T,worst.U,worst.H,worst.B0,worst.B1,worst.B2})
            std::cout<<" "<<digits(v);
        std::cout<<" "<<ie<<" "<<it<<"\n";
    }
};

void controls(const Grid& g) {
    int p=g.p,n=p+1;
    I wide=I(1)<<40, narrow=I(1)<<20;
    Field poly(n,n),alias(n,n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        poly(i,j)={2*S+mul(g.s[i],g.s[j]),g.s[i]-g.s[j]};
        I x=(i%2?-S:S)/2;
        alias(i,j)={x,0};
        assert(mul(x,mul(x,x))==x/4);
    }
    auto ds=derivative(poly,g,true),dr=derivative(poly,g,false);
    auto mix=derivative(ds,g,false);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        Z a{g.s[j],S}, b{g.s[i],-S};
        assert((ds(i,j)-a).one()<=wide && (dr(i,j)-b).one()<=wide);
        assert((mix(i,j)-unit).one()<=wide);
    }
    auto power=[](I x,int k) {
        I v=S;
        for (int i=0;i<k;++i) v=mul(x,v);
        return v;
    };
    for (int k:{0,1,2,5}) for (int i=0;i<n;++i) {
        I a=0;
        for (int j=0;j<n;++j) a=add(a,mul(g.J(i,j),power(g.s[j],k)));
        assert(mag(sub(a,power(g.s[i],k+1)/(k+1)))<=narrow);
    }
    Loss test;
    spectral(test,coeff(alias,g,g));
    assert(mag(sub(test.T,S/4))<=wide);
    I u=S/4;
    assert(u/4-mul(u,mul(u,u))==3*S/64 && test.T>3*S/64);
}
void report_probe(int m,int d,int n,int j,const Field& w) {
    for (int a=0;a<w.rows;++a) for (int b=0;b<w.cols;++b) {
        auto z=w(a,b);
        std::cout<<"P "<<m<<" "<<d<<" "<<n<<" "<<j<<" "<<a<<" "<<b
                 <<" "<<digits(z.x)<<" "<<digits(z.y)<<"\n";
    }
}
void evolve(const Params& t,const std::string& mask,const std::map<int,Grid>& grids,
            int m,int d) {
    assert(read()==m && read()==d);
    vector<Launch> input;
    input.emplace_back(d);
    for (int k=0;k<4;++k) input.emplace_back(2*d);
    auto mark=[&](int k) { return mask[((k+288)%288)/4]=='1'; };
    auto degree=[&](int k) { return d*(1+int(mark(k))); };
    vector<Edges> prev(288),next(288);
    for (int n=0;n<=36;++n) {
        Layer layer;
        Field worst_e,worst_t;
        for (int j=0;j<288;++j) {
            const Grid& p=grids.at(degree(j));
            const Grid& q=grids.at(degree(j-n));
            const Launch& v=input[mark(j)?1+j%4:0];
            const auto& a=prev[(j+287)%288].right;
            const auto& b=prev[j].top;
            Trial trial=n?march(p,q,t,a,b):initial(p,t,v);
            if (n) assert(joins(trial.w,a,b));
            if (n==1 && j==12) {
                assert(p.p!=q.p);
                auto left=a,lower=b;
                left[1].x=add(left[1].x,1);
                lower[1].y=add(lower[1].y,1);
                assert(!joins(trial.w,left,b) && !joins(trial.w,a,lower));
            }
            auto cost=measure(trial.w,p,q,t,n?nullptr:&v);
            layer.include(j,trial,cost);
            next[j].take(trial.w);
            if ((n==0 && j>=11 && j<=13) || (n==1 && (j==12 || j==13)))
                report_probe(m,d,n,j,trial.w);
            if (n==36) {
                if (j==layer.ie) worst_e=trial.w;
                if (j==layer.it) worst_t=trial.w;
            }
        }
        if (n==36) {
            report_probe(m,d,n,layer.ie,worst_e);
            if (layer.ie!=layer.it) report_probe(m,d,n,layer.it,worst_t);
        }
        layer.report(m,d,n);
        prev.swap(next);
    }
    std::cout.flush();
}
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Params t;
    std::string mask;
    std::cin>>mask;
    assert(mask.size()==72 && mask.substr(0,4)=="0001");
    std::map<int,Grid> grids;
    for (int d:{12,16,24,32,48}) {
        auto result=grids.try_emplace(d,d);
        assert(result.second);
        controls(result.first->second);
    }
    for (int m:{1,2}) for (int d:{12,16,24}) evolve(t,mask,grids,m,d);
    assert(read()==349);
    std::string extra;
    if (std::cin>>extra) return 2;
    return std::cout?0:3;
}
