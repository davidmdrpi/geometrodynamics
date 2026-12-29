// Exploratory diagnostic. Propagate each part of the linear comparison
// alone, even beyond where the full nonlinear proof stops.
#include "../vortex_signed/driver.hpp"

void isolate(const Coefficients& b,const Data& d,I h,const Transfers& tr,
             const Response& r,bool initial) {
    History linear(initial?seed(b,d):Norm{});
    int target=1;
    for(int n=0;n<=tr.N/3;n++) {
        Fields unused,base;
        residuals(b,State{},(n+1)*h,unused,base);
        Norm load{},box=linear.input;
        if(!initial) for(int i=0;i<8;i++) load[i]=h*base[i];
        for(int iter=0;;iter++) {
            require(iter<96,"linear cell bootstrap");
            Norm update=linear.input+tr.full*box+load;
            bool ok=true;
            for(int i=0;i<M;i++) if(update[i].h>=box[i].h) {
                box[i]=update[i].h*1.001+1.e-60;
                ok=false;
            }
            if(ok) break;
        }
        linear.advance(r,box,load);
        if((n*h).l>=target*.125) {
            cout<<b.phase<<" "<<initial<<" "<<target*.125<<" "
                <<linear.peak[10].h<<" "<<linear.peak[2].h<<"\n";
            if(target==4) return;
            target*=2;
        }
    }
    throw runtime_error("short diagnostic");
}

int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto&,auto& both,auto& init,const Chart& map,int n,int length) {
        Transfers tr(map,n,true);
        Response r(tr,length);
        for(int p=0;p<2;p++) for(bool initial:{true,false})
            isolate(both[p],init[p],map.dx,tr,r,initial);
    });
}
