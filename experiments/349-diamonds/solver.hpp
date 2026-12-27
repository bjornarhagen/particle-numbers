// Trial generator for 349. Values are integers in units of 2^-116.
#pragma once
#ifdef NDEBUG
#error "The arithmetic guards require assertions."
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace wave {
using std::vector;
using I = __int128_t;
constexpr int shift = 58;
constexpr I limb = I(1) << shift, S = limb * limb;
constexpr I tol = I(1) << 14;
static_assert((I(-3) >> 1) == -2 && (I(-1) & (limb-1)) == limb-1,
              "Need floor shifts of signed 128-bit values");

inline I add(I a, I b) {
    I out;
    bool bad = __builtin_add_overflow(a, b, &out);
    assert(!bad);
    return out;
}
inline I sub(I a, I b) {
    I out;
    bool bad = __builtin_sub_overflow(a, b, &out);
    assert(!bad);
    return out;
}
inline I times(I a, I b) {
    I out;
    bool bad = __builtin_mul_overflow(a, b, &out);
    assert(!bad);
    return out;
}
inline I mag(I x) { return x < 0 ? sub(0,x) : x; }

// High parts have magnitude <= 2^62. The two cross products together
// have magnitude <= 2^121. The result has magnitude <= 2^124.
inline I mul(I a, I b) {
    assert(a >= -16*S && a <= 16*S && b >= -16*S && b <= 16*S);
    int64_t ah = a >> shift, bh = b >> shift;
    int64_t al = a & (limb-1), bl = b & (limb-1);
    return I(ah)*bh + ((I(ah)*bl + I(al)*bh + ((I(al)*bl) >> shift)) >> shift);
}
inline I read() {
    std::string s;
    std::cin >> s;
    assert(std::cin && !s.empty());
    bool neg = s[0]=='-';
    assert(s.size() > size_t(neg));
    I x = 0;
    for (size_t k=neg; k<s.size(); ++k) {
        int d = s[k]-'0';
        assert(0<=d && d<=9);
        x = add(times(10,x),d);
    }
    return neg ? sub(0,x) : x;
}
inline std::string digits(I x) {
    if (x<0) return "-" + digits(mag(x));
    std::string s;
    do {
        s.push_back(char('0'+x%10));
        x /= 10;
    } while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Z {
    I x=0,y=0;
    I one() const { return add(mag(x),mag(y)); }
    I maxabs() const { return std::max(mag(x),mag(y)); }
    I sq() const { return add(mul(x,x),mul(y,y)); }
    Z scale(I s) const { return {mul(x,s),mul(y,s)}; }
    Z restore(int n) const { return {times(x,n),times(y,n)}; }
    Z div(int n) const { assert(n>0); return {x/n,y/n}; }
    Z operator+(Z b) const { return {add(x,b.x),add(y,b.y)}; }
    Z operator-(Z b) const { return {sub(x,b.x),sub(y,b.y)}; }
    bool operator==(Z b) const { return x==b.x && y==b.y; }
};
constexpr Z unit{S,0};

template<class T> struct Array {
    int rows,cols;
    vector<T> data;
    Array(int n=0,int m=0) : rows(n),cols(m),data(n*m) {}
    T& operator()(int i,int j) {
        assert(i>=0 && i<rows && j>=0 && j<cols);
        return data[i*cols+j];
    }
    const T& operator()(int i,int j) const {
        assert(i>=0 && i<rows && j>=0 && j<cols);
        return data[i*cols+j];
    }
};
using Field = Array<Z>;
using Map = Array<I>;
inline vector<I> values(int n) {
    vector<I> v(n);
    for (auto &a:v) a = read();
    return v;
}
inline Map matrix(int n,int m) {
    Map a(n,m);
    a.data = values(n*m);
    return a;
}
struct Grid {
    int p;
    vector<I> s,decay,growth;
    Map C,D,J,K,primitive;
    explicit Grid(int degree) : p(degree) {
        int n=p+1;
        assert(read()==p);
        s=values(n);
        decay=values(n);
        growth=values(n);
        C=matrix(n,n);
        D=matrix(n,n);
        J=matrix(n,n);
        K=matrix(n,n);
        primitive=matrix(n,2*p+2);
        assert(s[0]==0 && s[p]==S && decay[0]==S && growth[0]==S);
    }
};
struct Launch {
    vector<I> integral, velocity;
    explicit Launch(int p): integral(values(p+1)), velocity(values(p+1)) {}
};
struct Params {
    I h,d,c;
    Params(): h(read()),d(read()),c(read()) {
        assert(h>S/12 && h<S/11);
        assert(mag(sub(h,times(8,d)))<=8 && mag(sub(mul(h,h),times(4,c)))<=5);
    }
    Z force(Z w) const {
        I q = w.sq();
        assert(q>=0 && q<=64*S);
        return w.scale(mul(4*c,(17*(S/16)-q)/4));
    }
};

// Multiply each line along one coordinate by a real matrix. The split
// high parts fit in int64_t, even with complex input components.
inline Field transform(const Field& a,const Map& M,bool along_s) {
    int n=along_s?a.rows:a.cols, lines=along_s?a.cols:a.rows;
    assert(n==M.cols);
    Field out(along_s?M.rows:lines,along_s?lines:M.rows);
    for (int line=0;line<lines;++line) {
        for (int i=0;i<M.rows;++i) {
            Z z;
            const I *v=M.data.data()+i*n;
            const Z *f=a.data.data()+(along_s?line:line*n);
            int stride=along_s?lines:1;
            for (int j=0;j<n;++j) z=z+f[j*stride].scale(v[j]);
            if (along_s) out(i,line)=z;
            else out(line,i)=z;
        }
    }
    return out;
}
inline Field mapped(const Field& a,const Map& p,const Map& q) {
    return transform(transform(a,p,true),q,false);
}
inline Field coeff(const Field& a,const Grid& p,const Grid& q) {
    return mapped(a,p.C,q.C);
}
inline Field derivative(const Field& a,const Grid& g,bool along_s) {
    auto v=transform(a,g.D,along_s);
    for (auto &z:v.data) z=z.restore(2*g.p*g.p);
    return v;
}

// Add z T_i(x) T_j(-x) to a one-variable expansion.
inline void product(vector<Z>& poly,int i,int j,Z z) {
    Z h=z.div(2);
    if (j%2) h=Z{}-h;
    int k=std::abs(i-j);
    assert(i>=0 && j>=0 && i+j<int(poly.size()));
    poly[i+j]=poly[i+j]+h;
    poly[k]=poly[k]+h;
}
inline vector<Z> diagonal(const Field& a) {
    vector<Z> v(a.rows+a.cols-1);
    for (int i=0;i<a.rows;++i) for (int j=0;j<a.cols;++j)
        product(v,i,j,a(i,j));
    return v;
}

// Z(s)=integral from 0 to s of P_s(x,1-x). Expand the integral in r
// first. The constant in each primitive is set by its value at r=0.
inline vector<Z> diagonal_integral(const Field& source,const Grid& g) {
    auto a=coeff(source,g,g);
    int n=g.p+1;
    vector<Z> b(2*n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
        Z z=a(i,j);
        if (j==0) {
            product(b,i,0,z.div(2));
            product(b,i,1,z.div(2));
        } else if (j==1) {
            product(b,i,2,z.div(8));
            product(b,i,0,Z{}-z.div(8));
        } else {
            Z u=z.div(4*(j+1)), v=z.div(4*(j-1));
            product(b,i,j+1,u);
            product(b,i,j-1,Z{}-v);
            product(b,i,0,j%2?v-u:u-v);
        }
    }
    vector<Z> out(n);
    for (int i=0;i<n;++i) for (int j=0;j<2*n;++j)
        out[i]=out[i]+b[j].scale(g.primitive(i,j));
    return out;
}

struct Trial {
    Field w;
    I change=0;
    int count=0;
    explicit Trial(const Field& start):w(start) {}
    bool update(Field next) {
        assert(w.rows==next.rows && w.cols==next.cols);
        ++count;
        change=0;
        for (size_t i=0;i<w.data.size();++i)
            change=std::max(change,(next.data[i]-w.data[i]).maxabs());
        w=std::move(next);
        return change<=tol || count==20;
    }
};

inline Trial initial(const Grid& g,const Params& t,const Launch& v) {
    int p=g.p;
    Field start(p+1,p+1), h(p+1,p+1);
    for (int i=0;i<=p;++i) for (int j=0;j<=p;++j) {
        Z z{add(S,mul(t.d,sub(g.s[i],g.s[p-j]))),
            sub(v.integral[i],v.integral[p-j])};
        h(i,j)=z;
        start(i,j)=i+j==p ? unit : z.scale(mul(g.decay[i],g.growth[p-j]));
    }
    Trial trial(start);
    while (true) {
        Field f(p+1,p+1);
        for (int i=0;i<=p;++i) for (int j=0;j<=p;++j)
            f(i,j)=t.force(trial.w(i,j)).scale(mul(g.growth[i],g.decay[p-j]));
        Field P=mapped(f,g.J,g.J);
        auto z=diagonal_integral(f,g);
        Field next(p+1,p+1);
        for (int i=0;i<=p;++i) for (int j=0;j<=p;++j) {
            Z a=h(i,j)+P(i,j)-P(p-j,j)-z[i]+z[p-j];
            next(i,j)=i+j==p ? unit : a.scale(mul(g.decay[i],g.growth[p-j]));
        }
        if (trial.update(std::move(next))) return trial;
    }
}

struct Edges {
    vector<Z> top,right;
    void take(const Field& w) {
        top.resize(w.rows);
        right.resize(w.cols);
        for (int i=0;i<w.rows;++i) top[i]=w(i,w.cols-1);
        for (int j=0;j<w.cols;++j) right[j]=w(w.rows-1,j);
    }
};

inline bool joins(const Field& w,const vector<Z>& a,const vector<Z>& b) {
    if (int(a.size())!=w.cols || int(b.size())!=w.rows) return false;
    for (int i=0;i<w.rows;++i) if (!(w(i,0)==b[i])) return false;
    for (int j=0;j<w.cols;++j) if (!(w(0,j)==a[j])) return false;
    return true;
}
inline Trial march(const Grid& p,const Grid& q,const Params& t,
                   const vector<Z>& a,const vector<Z>& b) {
    int m=p.p+1,n=q.p+1;
    assert(int(a.size())==n && int(b.size())==m && a[0]==b[0]);
    Field h(m,n);
    for (int i=0;i<m;++i) for (int j=0;j<n;++j) {
        if (!i) h(i,j)=a[j];
        else if (!j) h(i,j)=b[i];
        else h(i,j)=a[j].scale(p.decay[i])+b[i].scale(q.decay[j])
                         -a[0].scale(mul(p.decay[i],q.decay[j]));
    }
    Trial trial(h);
    while (true) {
        Field f(m,n);
        for (int k=0;k<m*n;++k) f.data[k]=t.force(trial.w.data[k]);
        Field next=mapped(f,p.K,q.K);
        for (int k=0;k<m*n;++k) next.data[k]=next.data[k]+h.data[k];
        assert(joins(next,a,b));
        if (trial.update(std::move(next))) return trial;
    }
}
} // namespace wave
