// The proposer is untrusted. Reuse 351's single-launch cell generator.
#define main old_trial_351
#if __has_include("trial351.cpp")
#include "trial351.cpp"
#else
#include "../351-pulses/trial.cpp"
#endif
#undef main

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    Params par;
    std::string masks[2];
    for (auto& mask:masks) {
        std::cin>>mask;
        assert(mask.size()==72 && std::count(mask.begin(),mask.end(),'1')==36);
    }
    std::map<int,Grid> grids;
    for (int p:{12,16,24,32,48}) grids.try_emplace(p,p);
    vector<Launch> data[2];
    for (int m:{1,2}) for (int p:{12,16,24}) {
        assert(read()==m && read()==p);
        vector<Launch> v;
        v.emplace_back(p);
        for (int j=0;j<4;++j) v.emplace_back(2*p);
        if (p==24) data[m-1]=std::move(v);
    }
    assert(read()==349);
    for (int m:{1,2}) propose(par,masks[m-1],grids,m,data[m-1]);
    std::cout.flush();
    return std::cout?0:1;
}
