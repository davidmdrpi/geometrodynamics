#include "wave.hpp"

int run(int argc,char** argv) {
    require(argc==3 && fegetround()==FE_TONEAREST,"rounding mode");
    I radius=wide(stod(argv[1])),speed=wide(stod(argv[2]));
    require(radius.l>0 && radius.h<.125 && speed.l>0,"radii");
    constexpr int cells=512;
    Table table(cells);
    I end=read_number(),omega=pi/(2*end),step=end/cells,d=step+radius*1.25;
    int phase;
    require(bool(cin>>phase) && (phase==0 || phase==1),"phase");
    array<Coeff,13> rows;
    for(int i=0;i<13;i++) rows[i]=read_series(i==3 || i==8 || i==9,i==1 || i==5);
    for(int k=0;k<=degree;k+=2) rows[5][0]=rows[5][0]+rows[6][k];
    Free a;
    for(int j=0;j<cells;j++) a.cell(table,j,d,omega,step,radius,rows);
    a.finish();
    Data data(a,radius,omega,phase);
    Fields H{};

    for(int j=0;j<100;j++) {
        Fields rhs=image(a,data,radius,speed,H);

        double ratio=0;
        for(int i=0;i<8;i++) {
            if(rhs[i].h>=H[i].l) ratio=1;
            else ratio=max(ratio,(rhs[i]/H[i]).h);
        }
        if(ratio<1) {
            cout<<setprecision(17)<<ratio<<" "<<data.psi.h<<" "<<data.psix.h<<" "<<data.u.h<<"\n";
            for(auto values:{H,data.dx,data.v}) {
                for(I v:values) cout<<v.h<<" ";
                cout<<"\n";
            }
            return 0;
        }
        for(int i=0;i<8;i++) H[i]=max(H[i].h,1.02*rhs[i].h);
    }
    throw runtime_error("wave majorant");
}

int main(int argc,char** argv) {
    try {
        return run(argc,argv);
    } catch(const exception& e) {
        cerr<<e.what()<<"\n";
        return 1;
    }
}
