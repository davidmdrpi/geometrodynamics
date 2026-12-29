#pragma once
#include "lines.hpp"


// For each source cell, a sparse map on the two directions. Column
// order is (+ then -), with M components per direction.
struct Entry {
    int row,col;
    double re,im;
};
using Sparse=vector<Entry>;
using Bound=Mat<I>;
using Norm=Vec<I>;

constexpr int zones=7;
struct Region {
    Bound E{},F{};
};

struct Transfers {
    int N;
    vector<Sparse> cell;
    Bound full{};
    array<Region,zones> area;
    static int parity(int k,int pole) {
        k%=M;
        bool odd=pole?(k==3 || k==11):(k==5 || k==12);
        return k==4 || odd ? -1:1;
    }
    int zone(int i) const {
        if(i<0) i=-1-i;
        if(i>=N) i=2*N-1-i;
        for(int j=0;j<zones-1;j++) if(i*128<N*(1<<j)) return j;
        return zones-1;
    }
    explicit Transfers(int n):N(n),cell(3*n) {}
    template<class Observer=std::nullptr_t>
    Transfers(const Chart& chart,int n,bool average=false,Observer observe=nullptr):Transfers(n) {
        for(int x=0;x<N;x++) {
            Line b(chart,x),inner(chart,x,.5);
            using Row=array<C,2*M>;
            array<Row,2*M> L{};
            Bound A{},D{},half{},avg{},T{},B{};
            for(int side=0;side<2;side++) {
                Bound all{},err{},av{},partial{};
                for(int k=0;k<2*M;k++) {
                    Vec<C> in[2]{};
                    in[k/M][k%M]=1;
                    auto col=apply_line(b,1-2*side,in[side],in[1-side],average);
                    auto sub=apply_line(inner,1-2*side,in[side],in[1-side],average);
                    int j=k%M;
                    for(int i=0;i<M;i++) {
                        int row=i+side*M;
                        C a=col[i]*C(chart.dx);
                        C m=(sub[i]*C(chart.dx)).mid();
                        if(m.size().h<1e-18) m=C(0);
                        L[row][k]=m;
                        I dev=(a-m).size();
                        if constexpr (!std::is_same_v<Observer,std::nullptr_t>)
                            observe(x,row,k,m,dev);
                        all[i][j]=all[i][j]+a.size();
                        err[i][j]=err[i][j]+dev;
                        I inner_error=(sub[i]*C(chart.dx)-m).size();
                        av[i][j]=av[i][j]+.5*(dev+min(dev.h,inner_error.h));
                        partial[i][j]=partial[i][j]+(side==k/M?.5:1.)*m.size();
                    }
                }
                for(int i=0;i<M;i++) for(int j=0;j<M;j++) {
                    A[i][j]=max(A[i][j].h,all[i][j].h);
                    D[i][j]=max(D[i][j].h,err[i][j].h);
                    avg[i][j]=max(avg[i][j].h,av[i][j].h);
                    half[i][j]=max(half[i][j].h,partial[i][j].h);
                }
            }
            // Retained part and defect of the second Picard iterate.
            for(int side=0;side<2;side++) {
                Bound second{},abs_t{};
                for(int i=0;i<M;i++) for(int k=0;k<2*M;k++) {
                    int row=side*M+i,j=k%M;
                    C same,turn;
                    for(int l=0;l<M;l++) {
                        int a=side*M+l,b=(1-side)*M+l;
                        if(L[row][a].r.l || L[row][a].i.l)
                            same=same+L[row][a]*L[a][k];
                        if(L[row][b].r.l || L[row][b].i.l)
                            turn=turn+L[row][b]*L[b][k];
                    }
                    C z=C(int(row==k))+L[row][k]+.5*same;
                    if(side!=k/M) z=z+.5*turn;
                    C center=z.mid();
                    if(center.size().h<1e-18) center=C(0);
                    second[i][j]=second[i][j]+(z-center).size()
                        +(side==k/M?turn.size():.25*same.size()+.5*turn.size());
                    abs_t[i][j]=abs_t[i][j]+center.size();
                    if(center.r.l || center.i.l)
                        cell[N+x].push_back({row,k,center.r.l,center.i.l});
                }
                for(int i=0;i<M;i++) for(int j=0;j<M;j++) {
                    B[i][j]=max(B[i][j].h,second[i][j].h);
                    T[i][j]=max(T[i][j].h,abs_t[i][j].h);
                }
            }
            Bound R=D;
            for(int i=0;i<M;i++) for(int j=0;j<M;j++)
                for(int k=0;k<M;k++) R[i][j]=R[i][j]+A[i][k]*A[k][j];
            auto& a=area[zone(x)];
            for(int i=0;i<M;i++) for(int j=0;j<M;j++) {
                I e=avg[i][j]+B[i][j]+I(1e-11)*T[i][j], f=half[i][j]+int(i==j);
                for(int k=0;k<M;k++) {
                    e=e+half[i][k]*R[k][j];
                    f=f+half[i][k]*A[k][j];
                }
                a.E[i][j]=max(a.E[i][j].h,e.h);
                a.F[i][j]=max(a.F[i][j].h,f.h);
                full[i][j]=max(full[i][j].h,A[i][j].h);
                require(max({e.h,f.h,T[i][j].h})<1e40,"local map range");
            }
        }
        // Outside [0,X] reflect the coefficients and conjugate. At
        // the axis j,e are odd and at the equator c,e are odd.
        for(int x=0;x<N;x++) for(int pole:{0,1}) {
            for(auto a:cell[N+x]) {
                int s=parity(a.row,pole)*parity(a.col,pole);
                cell[(pole?3*N:N)-1-x].push_back(
                    {(a.row+M)%(2*M),(a.col+M)%(2*M),s*a.re,-s*a.im});
            }
        }
    }
};

// K[lag] is an upper bound on row sums of computed signed path
// coefficients, grouped by input field *after* path addition.
constexpr int stride=32;
struct alignas(64) Column {
    double re[stride],im[stride];
};
using Block=array<Column,2*M>;
struct Response {
    vector<Bound> K,E,F;
    Response(const Transfers& tr,int length,bool signed_paths=true):K(length+1),E(length+1),F(length+1) {
        require(length>0 && length<tr.N && length<=512,"response length");
        for(int i=0;i<M;i++) K[0][i][i]=1;
        for(auto& a:tr.area) for(int i=0;i<M;i++) for(int j=0;j<M;j++) {
            E[0][i][j]=max(E[0][i][j].h,a.E[i][j].h);
            F[0][i][j]=max(F[0][i][j].h,a.F[i][j].h);
        }
        // Positive comparison uses the same defect, with |T| in
        // place of T before any contributions meet.
        auto stencil=tr.cell;
        if(!signed_paths) for(auto& row:stencil) for(auto& a:row) {
            a.re=C(a.re,a.im).size().h;
            a.im=0;
        }
        vector<Block> A(length+1),B(length+1);
        for(int x=0;x<tr.N;x++) {
            A[0]=Block{};
            for(int i=0;i<2*M;i++) A[0][i].re[i]=1;
            for(int lag=1;lag<=length;lag++) {
                // For a given input direction either shift is unique.
                // The two directions populate disjoint columns.
                fill_n(B.begin(),lag+1,Block{});
                alignas(64) double sums[zones][M][stride]{};
                bool active[zones]{};
                for(int j=0;j<lag;j++) {
                    int site=tr.N+x+2*j-(lag-1);
                    for(auto e:stencil[site]) {
                        const Column& a=A[j][e.row];
                        Column& b=B[j+(e.col<M)][e.col];
                        for(int i=0;i<2*M;i++) {
                            b.re[i]+=a.re[i]*e.re-a.im[i]*e.im;
                            b.im[i]+=a.re[i]*e.im+a.im[i]*e.re;
                        }
                    }
                    int group[2]={tr.zone(site-tr.N+1),tr.zone(site-tr.N-1)};
                    active[group[0]]=active[group[1]]=true;
                    for(int k=0;k<2*M;k++) {
                        const Column& c=B[j+(k<M)][k];
                        for(int i=0;i<2*M;i++)
                            sums[group[k/M]][k%M][i]+=sqrt(c.re[i]*c.re[i]+c.im[i]*c.im[i]);
                    }
                }
                alignas(64) double sum[M][stride]{},err[M][stride]{},force[M][stride]{};
                for(int g=0;g<zones;g++) if(active[g]) {
                    auto& m=tr.area[g];
                    for(int k=0;k<M;k++) {
                        for(int i=0;i<2*M;i++) sum[k][i]+=sums[g][k][i];
                        for(int j=0;j<M;j++) {
                            double e=m.E[k][j].h,f=m.F[k][j].h;
                            if(e+f<1e-80) continue;
                            for(int i=0;i<2*M;i++) {
                                err[j][i]+=sums[g][k][i]*e;
                                force[j][i]+=sums[g][k][i]*f;
                            }
                        }
                    }
                }
                for(int j=0;j<M;j++) for(int i=0;i<2*M;i++) {
                    double a=sum[j][i];
                    require(a>=0 && a<1e40,"response range");
                    // Roundoff of these nonnegative sums only. Signed
                    // product defects are paid locally in area.E.
                    I& v=K[lag][i%M][j];
                    v=max(v.h,a*1.00000000001+1e-110);
                    I& e=E[lag][i%M][j];
                    I& f=F[lag][i%M][j];
                    e=max(e.h,err[j][i]*1.00000000001+1e-32);
                    f=max(f.h,force[j][i]*1.00000000001+1e-32);
                }
                A.swap(B);
            }
        }
    }
};
