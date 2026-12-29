#include "driver.hpp"

void enclose(const Coefficients& b,const Transfers& tr,const Response& r,
             I h,I time,History& linear,History& nonlinear) {
    Norm L=linear.input,H=nonlinear.input;
    for(int iter=0;iter<96;iter++) {
        Fields tail,base;
        residuals(b,polar_state(L+H),time,tail,base);
        Norm f{},g{};
        for(int i=0;i<8;i++) {
            f[i]=h*base[i];
            g[i]=h*tail[i];
        }
        Norm ls=linear.input+tr.full*L+f,hs=nonlinear.input+tr.full*H+g;
        bool ok=true;
        for(int i=0;i<M;i++) {
            if(ls[i].h>=L[i].h) {L[i]=ls[i].h*1.001+1.e-60;ok=false;}
            if(hs[i].h>=H[i].h) {H[i]=hs[i].h*1.001+1.e-60;ok=false;}
        }
        if(ok) {
            linear.advance(r,L,f);
            nonlinear.advance(r,H,g);
            return;
        }
    }
    throw runtime_error("cell bootstrap");
}

void run(const Coefficients& b,const Data& d,const Transfers& a,
         I h,const Response& response,bool sign) {
    History linear(seed(b,d)),nonlinear;
    int step=0;
    try {
        for(;step<=a.N/3;step++) {
            enclose(b,a,response,h,(step+1)*h,linear,nonlinear);
            if(step>0) {
                cout<<b.phase<<" "<<sign<<" "<<step<<" "<<(step*h).l;
                for(auto v:linear.peak) cout<<" "<<v.h;
                for(auto v:nonlinear.peak) cout<<" "<<v.h;
                cout<<"\n";
            }
            if((step*h).l>=.5) return;
        }
    } catch(const runtime_error& e) {
        cout<<b.phase<<" "<<sign<<" stop "<<step<<" "<<e.what()<<"\n";
        return;
    }
    throw runtime_error("short domain");
}

int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto&,auto& both,auto& init,const Chart& map,int N,int length) {
        Transfers tr(map,N);
        for(bool sign:{true,false}) {
            Response response(tr,length,sign);
            for(int p=0;p<=1;p++) run(both[p],init[p],tr,map.dx,response,sign);
            cout.flush();
        }
    });
}
