#include "response.hpp"
#include "remainder.hpp"

Norm operator+(Norm x,const Norm& y) {
    for(int i=0;i<M;i++) x[i]=x[i]+y[i];
    return x;
}
Norm operator*(I a,Norm x) {
    for(auto& v:x) v=a*v;
    return x;
}
Norm operator*(const Bound& A,const Norm& y) {
    Norm v{};
    for(int i=0;i<M;i++) for(int j=0;j<M;j++) v[i]=v[i]+A[i][j]*y[j];
    return v;
}
Norm seed(const Coefficients& b,const Data& d) {
    Norm z{};
    I shift=wide(.0062)*d.u;
    z[8]=z[9]=4*d.psi;
    z[10]=d.psi;
    z[0]=4*(shift+d.psix);
    z[1]=z[0]+b.u*z[9];
    z[2]=shift+d.psix;
    z[6]=b.phase*growth(4*d.psi)*b.a.f[11];
    z[7]=b.phase*growth(2*d.psi)*b.a.f[12];
    return z;
}
State polar_state(const Norm& box) {
    State s{};
    for(int i=0;i<8;i++) {
        s.p[i]=box[i];
        if(i!=4) s.y[i]=box[i<4?i+8:i+7];
    }
    return s;
}
// The two histories carry the inhomogeneous linear solution and the
// response to nonlinear forcing, both about the same affine predictor.
struct History {
    Norm input,peak{};
    vector<Norm> edges,boxes,loads;
    explicit History(Norm initial={}):input(initial) {}
    void advance(const Response& r,const Norm& box,const Norm& load) {
        for(int i=0;i<M;i++) peak[i]=max(peak[i].h,box[i].h);
        int n=int(edges.size());
        if(n==0) {
            // Only the upper triangle of a diamond is present at launch.
            input=box;
        } else {
            boxes.push_back(box);
            loads.push_back(load);
            int k=min(int(r.K.size())-1,n);
            input=r.K[k]*edges[n-k];
            for(int j=0;j<k;j++)
                input=input+r.E[j]*boxes[n-j-1]+r.F[j]*loads[n-j-1];
            for(auto& v:input) v=v+1e-48;
        }
        edges.push_back(input);
    }
};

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
    try {
        require(argc==3 && fegetround()==FE_TONEAREST,"arguments");
        int N=stoi(argv[1]),length=stoi(argv[2]);
        require(N>=128 && N<=4096 && length>0 && length<N && length<=512,"mesh");
        I rho=3./128,end,omega;
        array<array<Coeff,13>,2> data;
        vector<Coefficients> both;
        both.reserve(2);
        vector<Data> init;
        cout<<setprecision(17);
        for(int p=0;p<=1;p++) {
            I E=read_number();
            int phase;
            require(bool(cin>>phase) && phase==p,"phase");
            auto& rows=data[p];
            for(int i=0;i<13;i++) rows[i]=read_series(i==3 || i==8 || i==9,i==1 || i==5);
            for(int k=0;k<=degree;k+=2) rows[5][0]=rows[5][0]+rows[6][k];
            if(p==0) {end=E;omega=pi/(2*end);}
            else {
                require(E.l==end.l && E.h==end.h,"different length");
                for(int j=0;j<5;j++) for(int k=0;k<=degree;k++) {
                    auto f=data[0][j][k],g=data[1][j][k];
                    require(f.l==g.l && f.h==g.h,"different background");
                }
            }
            both.emplace_back(rows,end,rho);
            auto& b=both.back();
            b.phase=p;
            init.emplace_back(b.a,rho,omega,p,true);
            cout<<b.a.Q.h;
            for(auto v:init.back().dx) cout<<" "<<v.h;
            for(auto v:init.back().v) cout<<" "<<v.h;
            cout<<"\n";
        }
        Chart map(data[0],end,N,rho);
        Transfers tr(map,N);
        for(bool sign:{true,false}) {
            Response response(tr,length,sign);
            for(int p=0;p<=1;p++) run(both[p],init[p],tr,map.dx,response,sign);
            cout.flush();
        }
    } catch(const exception& e) {
        cerr<<e.what()<<"\n";
        return 1;
    }
}
