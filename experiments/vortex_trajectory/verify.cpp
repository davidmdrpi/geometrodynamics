#define VORTEX_TRAJECTORY
#include "check.hpp"

int main(int argc,char** argv) {
    return driver(argc,argv,[](const auto& rows,auto&,auto&,const Chart& map,int nx,int nt){
        require(nx==3584 && nt==512,"sampling grid");
        I freq0=pi/(2*map.x.back());
        Table table(nx);
        Schedule t(nt);
        for(int phase:{0,1}) {
            Proposal p;
            p.outer(freq0);
            Check result;
            for(int i=0;i<=nx;i++) {
                Background b(map,rows[phase],i,nx);
                Space x(table,i,freq0);
                result.cell(b,p,x,t,phase);
            }
            result.print();
            cout.flush();
        }
    });
}
