// Verify each stream using only the given launch and the proposed samples.
#define main old_verifier_351
#if __has_include("certify351.cpp")
#include "certify351.cpp"
#else
#include "../351-pulses/certify.cpp"
#endif
#undef main

namespace proof {
const std::string words[2]={
    "000110111111001110001001111110001110110001001110001001000000001110110110",
    "001101111110001110010001101110001101100000001110010010000010011111101110"
};

void identify(int m,const std::string& word) {
    require(word==words[m-1] && word.size()==72 &&
            std::count(word.begin(),word.end(),'1')==36,"wrong 381 launch");
}

void check_mask(const Constants& data,int m) {
    identify(m,data.mask);
    for (int j=-last;j<count;++j) {
        // Add two periods before division, including on the last layer.
        bool active=words[m-1][((j+2*count)/4)%72]=='1';
        require(data.marked(j)==active,"wrapped mask");
        require(data.axis(j).n==(active?49:25),"wrapped degree");
        if (j>=0) {
            int part=active?j%4+1:0;
            const auto& coefficients=data.initial(m,j);
            require(&coefficients==&data.velocity.at(5*(m-1)+part),"quarter");
            require(int(coefficients.size())==data.axis(j).n,"launch size");
            if (part==2) require(coefficients[1]>0,"rise");
            if (part==3) require(coefficients[1]<0,"fall");
            if (part!=2 && part!=3) require(coefficients[1]==0,"flat");
        }
    }
}

void run_one(const Constants& data,int m) {
    check_mask(data,m);
    test_inputs(data);
    vector<Faces> prev(count),next(count);
    for (int n=0;n<=last;++n) {
        Bounds stats;
        for (int j=0;j<count;++j) {
            auto cell=load(std::cin,m,n,j,data.axis(j).n,data.axis(j-n).n);
            check_faces(cell,prev,n,j);
            next[j].keep(cell);
            prove(data,m,n,j,cell,stats);
        }
        require(stats.nodes>=352800 && stats.nodes<=435744,"layer size");
        stats.record(m,n);
        prev.swap(next);
    }
}

void verify_pair() {
    Constants data;
    // The constructor consumes the 351 format marker. It cannot serve as input.
    std::string marker;
    marker.swap(data.mask);
    test_products();
    test_polynomials(data);
    std::string actual[2];
    for (int m:{1,2}) {
        auto& word=actual[m-1];
        std::cin>>word;
        identify(m,word);
        reject("wrong 381 launch",[&]{identify(m,marker);});
        reject("wrong 381 launch",[&]{identify(m,words[2-m]);});
        reject("wrong 381 launch",[&]{
            std::string changed=word;
            changed[0]=(changed[0]=='0'?'1':'0');
            identify(m,changed);
        });
    }
    require(read_int()==381 && std::cin.get()=='\n',"381 setup end");
    for (int m:{1,2}) {
        require(data.mask.empty(),"mask reuse");
        data.mask=actual[m-1];
        run_one(data,m);
        data.mask.clear();
    }
    finished(std::cin);
    std::cout.flush();
    require(std::cout.good(),"381 output");
}
} // namespace proof

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        proof::verify_pair();
    } catch (const std::exception& problem) {
        std::cerr<<"381 certificate rejected: "<<problem.what()<<"\n";
        return 1;
    }
    return 0;
}
