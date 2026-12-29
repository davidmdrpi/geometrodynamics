#include "particular.hpp"

void enclose(const Coefficients& b,const Transfers& tr,const Response& r,
             I h,int tick,History& linear,History& nonlinear,Particular* solution) {
    I time=(tick+1)*h;
    Norm L=linear.input,H=nonlinear.input;
    Norm peak{},defect{};
    Fields known{};
    if(solution && tick) {
        solution->advance(tick,peak,defect);
        known=pure(b,time);
    }
    for(int iter=0;iter<96;iter++) {
        Fields tail,base;
        residuals(b,polar_state(L+H+peak),time,tail,base);
        Norm f{},g=defect;
        for(int i=0;i<8;i++) {
            f[i]=h*base[i];
            I rest=tail[i]-known[i];
            require(rest.h>=0,"quadratic subtraction");
            g[i]=g[i]+h*rest.h;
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
            for(int i=0;i<M;i++)
                nonlinear.peak[i]=max(nonlinear.peak[i].h,(H[i]+peak[i]).h);
            return;
        }
    }
    throw runtime_error("cell bootstrap");
}

void run(const Coefficients& b,const Data& d,const Transfers& a,
         I h,const Response& response,Particular* solution) {
    History linear(seed(b,d)),nonlinear;
    int step=0;
    try {
        for(;step<=a.N/3;step++) {
            enclose(b,a,response,h,step,linear,nonlinear,solution);
            if(step>0) {
                cout<<b.phase<<" "<<bool(solution)<<" "<<step<<" "<<(step*h).l;
                for(auto v:linear.peak) cout<<" "<<v.h;
                for(auto v:nonlinear.peak) cout<<" "<<v.h;
                cout<<"\n";
            }
            if((step*h).l>=.5) return;
        }
    } catch(const runtime_error& e) {
        cout<<b.phase<<" "<<bool(solution)<<" stop "<<step<<" "<<e.what()<<"\n";
        return;
    }
    throw runtime_error("short domain");
}

int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto& rows,auto& both,auto& init,const Chart& map,int N,int length) {
        Matrix m(N);
        Transfers tr(map,N,true,std::ref(m));
        Response response(tr,length);
        for(int p=0;p<=1;p++) {
            Particular solution(m,map,rows[p],p);
            run(both[p],init[p],tr,map.dx,response,&solution);
            run(both[p],init[p],tr,map.dx,response,nullptr);
            cout.flush();
        }
    });
}
