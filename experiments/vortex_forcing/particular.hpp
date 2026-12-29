#pragma once
#include "quadratic.hpp"

// A signed, piecewise affine particular solution on the two null
// families. Proposals can be inexact. Check their residual throughout
// each diamond with outward endpoints before using them.
using Pair=array<C,2*M>;
struct Weight {
    int row,col;
    C center;
    I radius,size;
};
struct Matrix {
    vector<vector<Weight>> site;
    explicit Matrix(int n):site(n) {}
    void operator()(int x,int i,int j,C v,I d) {
        // Include the small interval tails even for zero centers.
        if(v.r.l || v.i.l || d.h>1e-100)
            site[x].push_back({i,j,v,d,v.size()});
    }
};

struct Particular {
    const Matrix& matrix;
    I step;
    vector<Polynomial> source;
    vector<Pair> last,next;
    Particular(const Matrix& m,const Chart& map,const Rows& rows,int phase):
        matrix(m),step(map.dx),last(m.site.size()),next(last.size()) {
        for(int i=0;i<int(last.size());i++)
            source.push_back(coefficients(map,i,rows,phase));
    }
    void advance(int tick,Norm& peak,Norm& defect) {
        int n=int(last.size());
        if(!tick) return; // zero on the initial half diamonds
        I time=step*I(tick-1,tick+1);
        for(int x=0;x<n;x++) {
            Pair a{},load{};
            for(int k=0;k<2*M;k++) {
                int y=x+(k<M?1:-1);
                if(y>=0 && y<n) a[k]=last[y][k];
                else a[k]=Transfers::parity(k,y>=n)*last[x][(k+M)%(2*M)].conj();
            }
            auto f=source[x].at(time);
            for(int k=0;k<8;k++) load[k]=load[k+M]=C(step)*f[k];
            auto& w=matrix.site[x];
            // Explicit midpoint proposal. Use point values on shared
            // edges, which are also the actual next incoming traces.
            Pair mid=a,out=a;
            for(int k=0;k<2*M;k++) mid[k]=mid[k]+.5*load[k];
            for(auto& e:w) mid[e.row]=mid[e.row]+.5*e.center*a[e.col];
            for(int k=0;k<2*M;k++) out[k]=out[k]+load[k];
            for(auto& e:w) out[e.row]=out[e.row]+e.center*mid[e.col].mid();
            Pair diff{},mean{},res{};
            array<I,2*M> height{},variation{};
            for(int k=0;k<2*M;k++) {
                C b=next[x][k]=out[k].mid();
                diff[k]=b-a[k];
                mean[k]=.5*(b+a[k]);
                res[k]=load[k]-diff[k];
                height[k]=max(a[k].size().h,b.size().h);
                variation[k]=.5*diff[k].size();
                peak[k%M]=max(peak[k%M].h,height[k].h);
            }
            array<I,2*M> pad{};
            for(auto& e:w) {
                res[e.row]=res[e.row]+e.center*mean[e.col];
                pad[e.row]=pad[e.row]+e.radius*height[e.col]+e.size*variation[e.col];
            }
            for(int k=0;k<2*M;k++) {
                require(height[k].h<1e30,"particular range");
                // At most 30 dropped radii <= 1e-100 per row.
                I cost=res[k].size()+pad[k]+1e-65;
                defect[k%M]=max(defect[k%M].h,cost.h);
            }
        }
        next.swap(last);
    }
};
