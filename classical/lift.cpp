// Interpolate a new row from every pair of old sites. The only cache
// identifies identical literal prefixes, with all their labelled lifts.
#include "binary.h"
#include "files.h"
#include <ctime>
#include <iostream>
#include <string>
using namespace std;
using namespace bin;

constexpr int G=13;
using Row=array<M,G>;
constexpr int W=91;
using Mask=array<uint64_t,W>;
Mask allow[65536]; // bit x iff good[x] plus the subscript is nonsingular
void init(){
    setup(); require(good.size()==64*W);
    for(int f=0;f<65536;++f) for(int i=0;i<W;++i){
        uint64_t w=0;
        for(int j=0;j<64;++j) w|=uint64_t(inv[good[64*i+j]^f]!=0)<<j;
        allow[f][i]=w;
    }
}
// Finite axes and graph columns numbered -1,0,...,g-1. Vertical is -2.
M val(const Row& r,int i){return i<0 ? 0 : r[i];}
M coef(const Row& a,int i,int k,int j){
    if(i==-2) return 0;
    return mul(inv[val(a,i)^a[k]],val(a,i)^a[j]);
}
M predicted(const Row& b,int i,int k,M t){
    if(i==-2) return val(b,k);
    return val(b,i)^mul(val(b,i)^b[k],t);
}
vector<Row> extend(const Row& a,int j,const vector<Row>& old){
    M t[G+2][G+2]{};
    for(int i=-2;i<j;++i) for(int k=i+1;k<j;++k) t[i+2][k+2]=coef(a,i,k,j);
    vector<Row> next;
    for(auto row:old){
        // (-2,-1) and (-2,0) already hold by membership in good.
        Mask bits=allow[a[j]]; // (-1,0)
        for(int k=1;k<j;++k) for(int i=-2;i<k;++i){
            const auto& ok=allow[predicted(row,i,k,t[i+2][k+2])];
            for(int l=0;l<W;++l) bits[l]&=ok[l];
        }
        for(int l=0;l<W;++l) for(auto w=bits[l];w;w&=w-1){
            row[j]=good[64*l+__builtin_ctzll(w)];
            next.push_back(row);
        }
    }
    return next;
}
// Eliminate the two leftmost sites of every four, then compare slopes.
bool adjacent(const Row& a,const Row& b,const Row& c,int g){
    for(int i=-2;i<g-3;++i) for(int k=i+1;k<g-2;++k){
        M slope[G];
        for(int j=k+1;j<g;++j){
            M t=coef(a,i,k,j);
            M u=b[j]^predicted(b,i,k,t), v=c[j]^predicted(c,i,k,t);
            require(inv[u] && inv[v]);
            slope[j]=mul(v,inv[u]);
            for(int h=k+1;h<j;++h) if(!inv[slope[h]^slope[j]]) return false;
        }
    }
    return true;
}
int main(int argc,char** argv){
    require(argc==4);
    string dir=argv[1]; int hi=stoi(argv[2]), limit=stoi(argv[3]);
    require(hi>=8 && hi<=G && limit>=0);
    auto frames=checked_input(dir+"/frames.txt");
    auto rows=checked_output(dir+"/rows.txt"), pairsout=checked_output(dir+"/edges.txt");
    auto counts=checked_output(dir+"/counts.csv");
    counts<<"g,id,rows,edges,triangles\n";
    init();
    Row a{},prev{};
    vector<Row> all[G+1]; all[1].push_back(Row{I});
    int n,id,last=0,done=0;
    while(frames>>n>>id){
        int g=n-2;require(1<=g && g<=G);
        for(int j=0;j<g;++j)require(bool(frames>>a[j]));
        if(g<8) continue;
        if(g>hi || (limit && done>=limit)) break;
        int j=1;
        while(j<min(g,last) && a[j]==prev[j]) ++j;
        for(;j<g;++j) all[j+1]=extend(a,j,all[j]);
        prev=a;last=g;++done;
        const auto& v=all[g];
        vector<vector<int>> lower(v.size());
        uint64_t E=0,T=0;
        for(int r=0;r<int(v.size());++r){
            rows<<g<<' '<<id<<' '<<r;
            for(int h=0;h<g;++h) rows<<' '<<v[r][h];
            rows<<'\n';
            for(int s=0;s<r;++s) if(adjacent(a,v[r],v[s],g)){
                pairsout<<g<<' '<<id<<' '<<s<<' '<<r<<'\n'; ++E;
                for(int z:lower[s]) if(binary_search(lower[r].begin(),lower[r].end(),z)) ++T;
                lower[r].push_back(s);
            }
        }
        counts<<g<<','<<id<<','<<v.size()<<','<<E<<','<<T<<'\n';
        if(id<2 || done%500==0) {
            cerr<<"g="<<g<<" id="<<id<<" prefixes";
            for(int p=1;p<=g;++p) cerr<<' '<<all[p].size();
            cerr<<" E="<<E<<" T="<<T<<" cpu="<<double(clock())/CLOCKS_PER_SEC<<"s\n";
        }
    }
    require(done && (limit || (last==hi && (hi<G || frames.eof()))));
    counts.close();rows.close();pairsout.close();
}
