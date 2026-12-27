// Streaming verifier for 351. This file is independent of the trial code.
// It reads enclosed maps and a sequence of proposed dyadic nodal values.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace proof {
using I = __int128_t;
using U = __uint128_t;
using std::vector;
constexpr I S = I(1) << 116;
constexpr int count = 288, last = 504;

inline void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
inline bool within(I x,I limit) {
    return -limit <= x && x <= limit;
}
inline I plus(I a,I b) {
    I result;
    require(!__builtin_add_overflow(a,b,&result),"integer addition");
    return result;
}
inline I minus(I a,I b) {
    I result;
    require(!__builtin_sub_overflow(a,b,&result),"integer subtraction");
    return result;
}
inline I times(I a,I b) {
    I result;
    require(!__builtin_mul_overflow(a,b,&result),"integer scaling");
    return result;
}
inline I absval(I x) { return x<0?minus(0,x):x; }

// The bounds in PLAN.md apply before every absolute value and product.
inline I product(I x,I y) {
    require(within(x,16*S) && within(y,16*S),"product domain");
#ifdef REVERSE
    static_assert((I(-1)>>58)==-1 && (I(-3)>>1)==-2,"floor shift");
    constexpr I low=(I(1)<<58)-1;
    static_assert((I(-1)&low)==low,"signed low bits");
    int64_t a=x>>58, b=x&low, c=y>>58, d=y&low;
    return I(a)*c + ((I(a)*d+I(b)*c+((I(b)*d)>>58))>>58);
#else
    U ax=x<0?-x:x, ay=y<0?-y:y;
    uint64_t a=ax>>64,b=ax,c=ay>>64,d=ay;
    U bd=U(b)*d;
    U middle=U(a)*d+U(b)*c+(bd>>64);
    I q=I((U(a)*c<<12)+(middle>>52));
    if ((x<0)==(y<0)) return q;
    bool remainder=uint64_t(bd)!=0 || (middle&((U(1)<<52)-1))!=0;
    return -q-I(remainder);
#endif
}

struct Pair {
    I x=0,y=0;
    bool operator==(Pair b) const { return x==b.x && y==b.y; }
    Pair operator+(Pair b) const { return {plus(x,b.x),plus(y,b.y)}; }
    Pair operator-(Pair b) const { return {minus(x,b.x),minus(y,b.y)}; }
    Pair by(I factor) const { return {product(x,factor),product(y,factor)}; }
    Pair scale(int factor) const { return {times(x,factor),times(y,factor)}; }
    I norm1() const { return plus(absval(x),absval(y)); }
    bool fits(I limit) const { return within(x,limit) && within(y,limit); }
};
constexpr Pair unit{S,0};

I read_int() {
    std::string s;
    std::cin>>s;
    require(std::cin && !s.empty(),"incomplete setup");
    size_t start=(s[0]=='-');
    require(start<s.size(),"invalid setup");
    I x=0;
    for (size_t i=start;i<s.size();++i) {
        int d=s[i]-'0';
        require(d>=0 && d<=9,"invalid setup digit");
        x=plus(times(x,10),d);
    }
    return start?-x:x;
}
std::string str(I value) {
    if (value<0) return "-"+str(absval(value));
    std::string result;
    do {
        result.push_back(char('0'+value%10));
        value/=10;
    } while(value);
    std::reverse(result.begin(),result.end());
    return result;
}
vector<I> values(int n,I limit) {
    vector<I> v(n);
    for (I &x:v) {
        x=read_int();
        require(within(x,limit),"bad setup value");
    }
    return v;
}

struct Axis {
    int n;
    vector<I> grid,coeff,diff;
    explicit Axis(int p):n(p+1) {
        require(read_int()==p,"map order");
        grid=values(n,S);
        require(grid.front()==0 && grid.back()==S,"map endpoints");
        coeff=values(n*n,2*S);
        diff=values(n*n,2*S);
    }
};
struct Constants {
    I damp=read_int(), c=read_int();
    Axis lo{24},hi{48};
    vector<vector<I>> velocity;
    std::string mask;
    Constants() {
        require(0<damp && damp<S/80 && 0<c && c<S/400,"wrong scales");
        for (int m=1;m<=2;++m) for (int j=0;j<=4;++j)
            velocity.push_back(values(j?49:25,8*S));
        std::cin>>mask;
        require(mask=="000100100101001010010010010001000010001000010000100000000000000010000001",
                "wrong mask");
    }
    bool marked(int j) const {
        int index=j%count;
        if (index<0) index+=count;
        require(index>=0 && index<count,"wrapped index");
        return mask[index/4]=='1';
    }
    const Axis& axis(int j) const { return marked(j)?hi:lo; }
    const vector<I>& initial(int m,int j) const {
        return velocity.at(5*(m-1)+(marked(j)?1+j%4:0));
    }
};

struct Table {
    int r,c;
    vector<Pair> data;
    Table(int nr,int nc):r(nr),c(nc),data(nr*nc) {}
    Pair at(int i,int j) const { return data.at(i*c+j); }
};
Table apply(const Table& a,const Axis& axis,bool first,bool derivative) {
    int n=first?a.r:a.c, blocks=first?a.c:a.r;
    require(n==axis.n,"matrix shape");
    const vector<I>& matrix=derivative?axis.diff:axis.coeff;
    Table out(a.r,a.c);
    int stride=first?blocks:1;
    for (int j=0;j<blocks;++j) {
        int offset=first?j:j*n;
        for (int i=0;i<n;++i) {
            Pair sum;
            for (int k=0;k<n;++k) {
#ifdef REVERSE
                int l=n-1-k;
#else
                int l=k;
#endif
                sum=sum+a.data[offset+l*stride].by(matrix[i*n+l]);
            }
            out.data[offset+i*stride]=derivative?sum.scale(2*(n-1)*(n-1)):sum;
        }
    }
    return out;
}
vector<Pair> trace(const Table& modes) {
    vector<Pair> t(modes.r+modes.c-1);
    for (int i=0;i<modes.r;++i) for (int j=0;j<modes.c;++j) {
        Pair z=modes.at(i,j);
        Pair h{z.x/2,z.y/2};
        if (j&1) h=Pair{}-h;
        int k=i>=j?i-j:j-i;
        t[i+j]=t[i+j]+h;
        t[k]=t[k]+h;
    }
    return t;
}
I tail(vector<I> a) {
    int n=int(a.size());
    vector<I> total(n+1);
    for (int k=n-1;k>=0;--k) {
        a[k]/=4;
        total[k]=plus(total[k+1],a[k]);
    }
    I sum=0;
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        int from=std::max(0,n-i-j);
        sum=plus(sum,product(product(a[i],a[j]),total[from]));
    }
    return times(64,sum);
}
struct Bounds {
    I E=0,T=0,U2=0,H=0,B0=0,B1=0,B2=0;
    int nodes=0;
    void include_modes(const Table& a) {
        int p=a.r-1,q=a.c-1;
        vector<I> s(a.r),r(a.c);
        I mass=0, h=0;
        for (int i=0;i<=p;++i) for (int j=0;j<=q;++j) {
            I value=a.at(i,j).norm1();
            mass=plus(mass,value);
            s[i]=plus(s[i],value);
            r[j]=plus(r[j],value);
            h=plus(h,plus(times(value/(p*p),i*i),times(value/(q*q),j*j)));
        }
        require(mass<=16*S,"coefficient norm");
        T=std::max(T,times(2,plus(tail(s),tail(r))));
        H=std::max(H,h);
    }
    void launch(const vector<Pair>& z,const vector<Pair>& a,
                const vector<Pair>& b,const vector<I>& hv) {
        I x=0,y=0,w=0;
        for (size_t k=0;k<z.size();++k) {
            Pair v{0,k<hv.size()?hv[k]:0};
            x=plus(x,(z[k]-(k?Pair{}:unit)).norm1());
            y=plus(y,(a[k]+b[k]-v).norm1());
            w=plus(w,(a[k]-b[k]).norm1());
        }
        B0=std::max(B0,x);
        B1=std::max(B1,y);
        B2=std::max(B2,w);
    }
    void record(int m,int n) const {
        std::cout<<"L "<<m<<" "<<n<<" "<<nodes;
        for (I x:{E,T,U2,H,B0,B1,B2}) std::cout<<" "<<str(x);
        std::cout<<"\n";
    }
};

void prove(const Constants& maps,int m,int n,int j,const Table& w,Bounds& stats) {
    const auto& p=maps.axis(j);
    const auto& q=maps.axis(j-n);
    require(p.n==w.r && q.n==w.c,"cell shape");
    stats.nodes+=w.r*w.c;
    Table left=apply(w,p,true,true),right=apply(w,q,false,true);
    for (const auto* derivative:{&left,&right})
        for (Pair z:derivative->data) require(z.fits(8*S),"first derivative");
    Table mixed=apply(left,q,false,true);
    for (size_t k=0;k<w.data.size();++k) {
        Pair z=w.data[k];
        I square=plus(product(z.x,z.x),product(z.y,z.y));
        require(square>=0 && square<=64*S,"squared radius");
        stats.U2=std::max(stats.U2,square);
        I force=product(8*maps.c,(S-square)/8);
        Pair R=mixed.data[k]+(left.data[k]+right.data[k]).by(maps.damp)-z.by(force);
        stats.E=std::max(stats.E,times(R.norm1(),2*(std::max(w.r,w.c)-1)));
    }
    auto modes=[&](const Table& v) {
        return apply(apply(v,p,true,false),q,false,false);
    };
    auto f=modes(w);
    stats.include_modes(f);
    if (n==0 || n==last) {
        auto z=trace(f), a=trace(modes(left)), b=trace(modes(right));
        if (n==0) {
            stats.launch(z,a,b,maps.initial(m,j));
        } else {
            for (size_t k=0;k<z.size();++k) {
                std::cout<<"P "<<m<<" "<<j<<" "<<k;
                for (Pair u:{z[k],a[k],b[k],k?Pair{}:w.at(0,w.c-1),k?Pair{}:w.at(w.r-1,0)})
                    std::cout<<" "<<str(u.x)<<" "<<str(u.y);
                std::cout<<"\n";
            }
        }
    }
}

struct Faces {
    vector<Pair> top,right;
    void keep(const Table& a) {
        top.resize(a.r);
        right.resize(a.c);
        for (int i=0;i<a.r;++i) top[i]=a.at(i,a.c-1);
        for (int j=0;j<a.c;++j) right[j]=a.at(a.r-1,j);
    }
};
void check_faces(const Table& a,const vector<Faces>& old,int n,int j) {
    if (n==0) {
        require(a.c==a.r,"initial shape");
        for (int k=0;k<a.r;++k)
            require(a.at(k,a.c-1-k)==unit,"launch diagonal");
        return;
    }
    const auto& left=old.at(j==0?count-1:j-1).right;
    const auto& lower=old.at(j).top;
    require(int(left.size())==a.c && int(lower.size())==a.r,"join shape");
    for (int k=0;k<a.c;++k) require(a.at(0,k)==left[k],"left join");
    for (int k=0;k<a.r;++k) require(a.at(k,0)==lower[k],"bottom join");
}

uint32_t index(std::istream& in) {
    uint8_t b[4];
    in.read(reinterpret_cast<char*>(b),4);
    require(in.gcount()==4 && in.good(),"truncated index");
    return uint32_t(b[0])+(uint32_t(b[1])<<8)+(uint32_t(b[2])<<16)+(uint32_t(b[3])<<24);
}
I sample(const uint8_t* bytes) {
    U u=0;
    for (int i=15;i>=0;--i) u=(u<<8)+bytes[i];
    if (u<=U(6*S)) return I(u);
    U magnitude=U(0)-u;
    require(magnitude<=U(6*S),"sample domain");
    return -I(magnitude);
}
Table load(std::istream& in,int m,int n,int j,int a,int b) {
    for (int k:{m,n,j,a,b}) require(index(in)==uint32_t(k),"index or shape");
    Table w(a,b);
    vector<uint8_t> bytes(w.data.size()*32);
    auto size=std::streamsize(bytes.size());
    in.read(reinterpret_cast<char*>(bytes.data()),size);
    require(in.good() && in.gcount()==size,"truncated cell");
    for (size_t i=0;i<w.data.size();++i) {
        auto u=bytes.data()+32*i;
        w.data[i]={sample(u),sample(u+16)};
    }
    return w;
}
void finished(std::istream& in) {
    require(in.get()==std::istream::traits_type::eof() && in.eof() && !in.bad(),"trailing data");
}
template<class Action> void reject(const std::string& reason,Action action) {
    try {
        action();
    } catch (const std::runtime_error& e) {
        require(e.what()==reason,"unexpected rejection reason");
        return;
    }
    throw std::runtime_error("missed rejection: "+reason);
}
void test_products() {
    // Same ordered list as Python. Check high parts, remainders and both signs.
    vector<I> magnitude{0,1};
    for (I x:{I(1)<<58,I(1)<<64,S,16*S})
        for (int d=-1;d<=1;++d) if (x+d<=16*S) magnitude.push_back(x+d);
    for (I a:magnitude) for (I b:magnitude) for (I x:{a,-a}) for (I y:{b,-b})
        require(product(x,y)==read_int(),"product disagreement");
    reject("product domain",[]{ product(-16*S-1,1); });
    require(read_int()==351 && std::cin.get()=='\n',"setup end");
}
void test_inputs(const Constants& maps) {
    for (int n=0;n<=last-count;++n) for (int j=0;j<count;++j)
        require(maps.marked(j-n)==maps.marked(j-n-count),"period");
    Table flat(25,25);
    std::fill(flat.data.begin(),flat.data.end(),unit);
    vector<Faces> old(count);
    old[0].keep(flat);
    old.back().keep(flat);
    check_faces(flat,old,0,0);
    check_faces(flat,old,1,0);
    auto bad_face=[&](int n,int i,int j,const char* message) {
        auto bad=flat;
        bad.data[i*bad.c+j].y=1;
        reject(message,[&]{check_faces(bad,old,n,0);});
    };
    bad_face(1,0,7,"left join");
    bad_face(1,9,0,"bottom join");
    bad_face(1,0,0,"left join");
    bad_face(0,12,12,"launch diagonal");
    Table seam(25,49),end(49,49);
    for (int k=0;k<49;++k) {
        Pair x{S+k,-k};
        end.data[48*49+k]=x;
        seam.data[k]=x;
    }
    for (int k=0;k<25;++k) seam.data[k*49]=unit;
    old.back().keep(end);
    check_faces(seam,old,1,0);
    std::reverse(old.back().right.begin(),old.back().right.end());
    reject("left join",[&]{check_faces(seam,old,1,0);});
    Table mixed(49,25);
    std::fill(mixed.data.begin(),mixed.data.end(),unit);
    old[11].keep(flat);
    old[12].keep(mixed);
    check_faces(mixed,old,1,12);

    std::string bytes(20+25*25*32,0);
    bytes[0]=1;
    bytes[12]=bytes[16]=25;
    auto attempt=[&](const std::string& s) {
        std::istringstream in(s);
        load(in,1,0,0,25,25);
        finished(in);
    };
    attempt(bytes);
    reject("index or shape",[&]{auto b=bytes; b[12]=49; attempt(b);});
    reject("index or shape",[&]{auto b=bytes; b[8]=1; attempt(b);});
    reject("sample domain",[&]{auto b=bytes; b[35]=char(128); attempt(b);});
    reject("truncated cell",[&]{attempt(bytes.substr(0,bytes.size()-1));});
    reject("truncated index",[&]{attempt(bytes.substr(0,3));});
    reject("trailing data",[&]{attempt(bytes+"x");});
}

void test_polynomials(const Constants& maps) {
    for (const Axis* p:{&maps.lo,&maps.hi}) for (const Axis* q:{&maps.lo,&maps.hi}) {
        Table f(p->n,q->n), ripple(p->n,q->n);
        for (int i=0;i<f.r;++i) for (int j=0;j<f.c;++j) {
            I x=p->grid[i],y=q->grid[j];
            f.data[i*f.c+j]={2*S+product(x,y),x-y};
            ripple.data[i*f.c+j]={i%2?-S/2:S/2,0};
        }
        auto s=apply(f,*p,true,true),r=apply(f,*q,false,true);
        auto sr=apply(s,*q,false,true);
        I tol=I(1)<<42;
        for (int i=0;i<f.r;++i) for (int j=0;j<f.c;++j) {
            require((s.at(i,j)-Pair{q->grid[j],S}).fits(tol),"test first s");
            require((r.at(i,j)-Pair{p->grid[i],-S}).fits(tol),"test first r");
            require((sr.at(i,j)-unit).fits(tol),"test mixed");
        }
        Bounds test;
        test.include_modes(apply(apply(ripple,*p,true,false),*q,false,false));
        require(within(minus(test.T,S/4),I(1)<<39),"hidden cubic");
    }
}

void certify(const Constants& maps) {
    for (int m=1;m<=2;++m) {
        vector<Faces> old(count),next(count);
        for (int n=0;n<=last;++n) {
            Bounds stats;
            for (int j=0;j<count;++j) {
                Table a=load(std::cin,m,n,j,maps.axis(j).n,maps.axis(j-n).n);
                check_faces(a,old,n,j);
                next[j].keep(a);
                prove(maps,m,n,j,a,stats);
            }
            stats.record(m,n);
            old.swap(next);
        }
    }
    finished(std::cin);
    std::cout.flush();
    require(std::cout.good(),"output error");
}
} // namespace proof

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        proof::Constants constants;
        proof::test_products();
        proof::test_inputs(constants);
        proof::test_polynomials(constants);
        proof::certify(constants);
    } catch (const std::exception& e) {
        std::cerr<<"351 certificate rejected: "<<e.what()<<"\n";
        return 1;
    }
    return 0;
}
