// Propose nodal values only. No correctness decision is made in this process.
#if __has_include("solver.hpp")
#include "solver.hpp"
#else
#include "../349-diamonds/solver.hpp"
#endif
using namespace wave;

namespace {
void emit(int m,int n,int j,const Field& w) {
    vector<uint8_t> bytes(20+32*w.data.size());
    size_t k=0;
    for (int index:{m,n,j,w.rows,w.cols}) {
        for (int l=0;l<4;++l) bytes[k++]=uint8_t(uint32_t(index)>>(8*l));
    }
    for (Z z:w.data) for (I x:{z.x,z.y}) {
        __uint128_t t=__uint128_t(x);
        for (int l=0;l<16;++l) {
            bytes[k++]=uint8_t(t);
            t>>=8;
        }
    }
    assert(k==bytes.size());
    std::cout.write(reinterpret_cast<const char*>(bytes.data()),bytes.size());
    assert(std::cout.good());
}
void propose(const Params& par,const std::string& mask,
             const std::map<int,Grid>& grid,int m,const vector<Launch>& input) {
    auto marked=[&](int j) {
        int i=((j%288)+288)%288;
        return mask.at(i/4)=='1';
    };
    auto axis=[&](int j)->const Grid& { return grid.at(marked(j)?48:24); };
    vector<Edges> prev(288),next(288);
    for (int layer=0;layer<=504;++layer) {
        for (int j=0;j<288;++j) {
            const auto& p=axis(j);
            const auto& q=axis(j-layer);
            const auto& k=input.at(marked(j)?1+j%4:0);
            Trial result=layer==0 ? initial(p,par,k)
                : march(p,q,par,prev[(j+287)%288].right,prev[j].top);
            emit(m,layer,j,result.w);
            next[j].take(result.w);
        }
        prev.swap(next);
        if (layer%72==0) std::cerr<<"351 trial "<<m<<" layer "<<layer<<" of 504\n";
    }
}
} // namespace

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Params par;
    std::string mask;
    std::cin>>mask;
    assert(mask.size()==72);
    std::map<int,Grid> grids;
    for (int p:{12,16,24,32,48}) grids.try_emplace(p,p);
    // Consume the identical setup as 349 before emitting anything.
    vector<Launch> data[2];
    for (int m:{1,2}) for (int p:{12,16,24}) {
        assert(read()==m && read()==p);
        vector<Launch> v;
        v.emplace_back(p);
        for (int j=0;j<4;++j) v.emplace_back(2*p);
        if (p==24) data[m-1]=std::move(v);
    }
    assert(read()==349);
    for (int m:{1,2}) propose(par,mask,grids,m,data[m-1]);
    std::cout.flush();
    return std::cout?0:1;
}
