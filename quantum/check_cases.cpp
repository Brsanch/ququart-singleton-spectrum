#include <cstdint>
#include <string>
// Independent scalar arithmetic. Use only reps, labeled rows and claimed answers.
#include <algorithm>
#include <array>
#include <atomic>
#include <bitset>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <thread>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using W=uint64_t;
using R=array<int,7>;
using A=array<R,5>;
constexpr int I=33825;
int row(int x,int i){return (x>>(4*i))&15;}
int mult(int x,int y){
    int z=0;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(x&(1<<(4*i+j)))z^=row(y,j)<<(4*i);
    return z;
}
int inverse[65536],form[64];
bool nonsing(int rows[],int n){
    int base[16]={};
    for(int i=0;i<n;i++){
        int x=rows[i];
        while(x&&base[__builtin_ctz(x)])x^=base[__builtin_ctz(x)];
        if(!x)return false;
        base[__builtin_ctz(x)]=x;
    }
    return true;
}
void init(){
    for(int m=0;m<=65535;m++){
        int r[4];for(int i=0;i<4;i++)r[i]=row(m,i);
        if(!nonsing(r,4))continue;
        for(int x=1;x<16;x++){
            int y=0;for(int j=0;j<4;j++)if(x>>j&1)y^=r[j];
            if(__builtin_popcount(y)==1)inverse[m]|=x<<(4*__builtin_ctz(y));
        }
        assert(mult(m,inverse[m])==I);
    }
    const int generators[]={0x12,0x104,0x1008,0x240,0x2080,0x4800};
    for(int k=0;k<64;k++)for(int j=0;j<6;j++)if(k>>j&1)form[k]^=generators[j];
    int ok=0;for(int m:form)ok+=inverse[m]!=0;
    assert(ok==28&&form[0]==0);
}
// Direct binary rank for any submatrix with up to four block rows.
bool square(const A &m,int rs,int cs){
    int r[16]{},n=0;
    for(int a=0;a<4;a++)if(rs>>a&1)for(int h=0;h<4;h++){
        for(int j=0;j<7;j++)if(cs>>j&1)r[n]=16*r[n]+row(m[a][j],h);
        n++;
    }
    return nonsing(r,n);
}
bool all(const A &m,int t,int g){
    for(int r=1;r<(1<<t);r++)for(int c=1;c<(1<<g);c++)
        if(__builtin_popcount(r)==__builtin_popcount(c)&&!square(m,r,c))return false;
    return true;
}
using Col=bitset<160>;
vector<W> relations(const vector<Col>&cols,int height){
    Col pivot[160];W support[160]{};
    vector<W> basis;
    for(int j=0;j<(int)cols.size();j++){
        Col x=cols[j];W u=W(1)<<j;
        for(int h=height-1;h>=0;h--)if(x[h]){
            if(!support[h]){support[h]=u;pivot[h]=x;break;}
            x^=pivot[h];u^=support[h];
        }
        if(x.none())basis.push_back(u);
    }
    return basis;
}
vector<W> span(const vector<W>&b){
    vector<W> v(1);
    for(int i=1;i<(1<<(int)b.size());i++)v.push_back(v[i&(i-1)]^b[__builtin_ctz(i)]);
    return v;
}
vector<W> equations(const A&m,int t,int g){
    vector<Col> cols;
    for(int j=0;j<g;j++)for(int k=1;k<64;k*=2){
        Col x;int l=0;
        for(int a=0;a<t;a++)for(int b=a+1;b<t;b++){
            int y=mult(m[a][j],form[k]);
            for(int u=0;u<4;u++)for(int v=0;v<4;v++)
                x[l++]=__builtin_parity(row(y,u)&row(m[b][j],v));
        }
        cols.push_back(x);
    }
    return relations(cols,t*(t-1)*8);
}
bool valid(const A&m,W u,vector<Col>&cols){
    int D[3]={};
    cols.assign(24,Col{});
    for(int j=0;j<6;j++){
        int k=form[(u>>(6*j))&63];
        if(!inverse[k])return false;
        for(int a=0;a<3;a++){
            int y=mult(m[a][j],k);
            for(int i=0;i<4;i++)for(int h=0;h<4;h++){
                D[a]^=__builtin_parity(row(y,i)&row(m[a][j],h))<<(4*i+h);
                cols[4*j+h][4*a+i]=(row(y,i)>>h)&1;
            }
        }
    }
    return inverse[D[0]]&&inverse[D[1]]&&inverse[D[2]];
}
// Generate all 4096 actual words of B. For a given J, mark exactly the
// restrictions seen. Keep only words in the candidate list that miss them.
vector<W> escape(const A&m,vector<W> possible){
    vector<W> b;
    for(int a=0;a<3;a++)for(int h=0;h<4;h++){
        W y=1<<(4*a+h);
        for(int j=0;j<6;j++)y|=W(row(m[a][j],h))<<(12+4*j);
        b.push_back(y);
    }
    auto words=span(b);
    uint8_t seen[65536]{};
    int site=0;
    for(int a=0;a<9;a++)for(int i=0;i<a;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
        auto project=[&](W y)->int{
            return (y>>(4*a)&15)*4096+(y>>(4*i)&15)*256+(y>>(4*j)&15)*16+(y>>(4*k)&15);
        };
        site++;
        for(W y:words)seen[project(y)]=site;
        possible.erase(remove_if(possible.begin(),possible.end(),[&](W x){
            return seen[project(x<<12)]==site;
        }),possible.end());
    }
    assert(site==126);
    sort(possible.begin(),possible.end());
    return possible;
}
struct Data{
    R m{I};
    vector<R> rows;
    vector<int> dim;
    vector<map<W,vector<W>>> solutions;
    set<pair<int,int>> edges;
    set<array<int,3>> tris;
};
vector<Data> catalogue[8];
void read(){
    ifstream reps("reps.txt"),rows("rows.txt"),six("q6.txt"),hit("assignments.txt"),
             seven("q7.txt"),edges("edges.txt"),tri("triangles.txt");
    int n,k;
    while(reps>>n>>k){
        Data d;
        for(int j=1;j<n-2;j++)assert(reps>>d.m[j]);
        if(n>=8){assert(k==(int)catalogue[n-2].size());catalogue[n-2].push_back(d);}
    }
    while(rows>>n>>k){
        R r{I};for(int i=1;i<n;i++)assert(rows>>r[i]);
        catalogue[n].at(k).rows.push_back(r);
    }
    for(int id=0;id<(int)catalogue[6].size();id++){
        Data &d=catalogue[6][id];d.solutions.resize(d.rows.size());
        for(int i=0;i<(int)d.rows.size();i++){
            int a,b,h,l;assert(six>>a>>b>>h>>l);assert(a==id&&b==i&&l>=0);d.dim.push_back(h);
            for(int j=0;j<l;j++){
                W u;int cnt;assert(hit>>a>>b>>u>>cnt);assert(a==id&&b==i&&cnt>=0&&cnt<15);
                vector<W> v(cnt);for(auto &x:v)assert(hit>>x);
                assert(d.solutions[i].emplace(u,v).second);
            }
        }
    }
    for(int id=0;id<(int)catalogue[7].size();id++){
        Data &d=catalogue[7][id];
        int a,b,c,e,t;assert(seven>>a>>n>>e>>t);assert(a==id&&n==(int)d.rows.size()&&e>=0&&t>=0);
        for(int i=0;i<e;i++){
            assert(edges>>a>>b>>c);assert(a==id&&d.edges.emplace(b,c).second);
        }
        for(int i=0;i<t;i++){
            int r,dim;assert(tri>>a>>b>>c>>r>>dim);assert(a==id&&dim==0&&d.tris.insert({b,c,r}).second);
        }
    }
    for(auto f:{&reps,&rows,&six,&hit,&seven,&edges,&tri}){*f>>ws;assert(f->eof());}
}
void check6(A &m,const Data&d){
    for(int i=0;i<(int)d.rows.size();i++){
        m[2]=d.rows[i];
        auto V=equations(m,3,6);
        assert((int)V.size()==d.dim[i]);
        map<W,vector<W>> found;
        for(auto u:span(V)){
            vector<Col> cols;
            if(!valid(m,u,cols))continue;
            auto B=relations(cols,12);assert(B.size()==12);
            auto good=escape(m,span(B));
            assert(good.size()<15);
            found[u]=good;
        }
        assert(found==d.solutions[i]);
    }
}
using Ratios=array<int,21>;
Ratios ratios(const R &r){
    Ratios x;
    int p=0;
    for(int i=0;i<7;i++)for(int j=0;j<i;j++)x[p++]=mult(inverse[r[j]],r[i]);
    return x;
}
bool edge(A&m,const Ratios&x,const Ratios&y){
    for(int j=0;j<21;j++)if(!inverse[x[j]^y[j]])return false;
    for(int z=1;z<128;z++){
        int k=__builtin_popcount(z);
        if(k==3&&(!square(m,13,z)||!square(m,14,z)))return false;
        if(k==4&&!square(m,15,z))return false;
    }
    return true;
}
void check7(A &m,const Data&d){
    vector<Ratios> T;
    for(auto &r:d.rows)T.push_back(ratios(r));
    set<pair<int,int>> edges;
    for(int i=0;i<(int)T.size();i++){
        m[2]=d.rows[i];
        for(int j=i+1;j<(int)T.size();j++){
            m[3]=d.rows[j];
            if(edge(m,T[i],T[j])){assert(all(m,4,7));edges.emplace(i,j);}
        }
    }
    assert(edges==d.edges);
    set<array<int,3>> triangles;
    for(auto [i,j]:edges)for(auto [b,k]:edges)if(b==j&&edges.count({i,k})){
        m[2]=d.rows[i];m[3]=d.rows[j];m[4]=d.rows[k];
        assert(equations(m,5,7).empty());triangles.insert({i,j,k});
    }
    assert(triangles==d.tris);
}
// Independent known-positive geometric fixture over F2[z]/(z^4+z+1).
int field(int a,int b){
    int x=0;
    for(;b;b>>=1){
        if(b&1)x^=a;
        a<<=1;if(a&16)a^=19;
    }
    return x;
}
int regular(int a){
    int m=0;
    for(int i=0;i<4;i++)m|=field(a,1<<i)<<(4*i);
    return m;
}
void controls(){
    A m{};
    for(int a=0;a<4;a++)for(int j=0;j<7;j++){
        int d=inverse[regular(a^(4+j))];
        m[a][j]=mult(mult(d,regular(4+j)),mult(regular(a^4),inverse[regular(4)]));
    }
    assert(all(m,4,7)&&edge(m,ratios(m[2]),ratios(m[3])));
    vector<W> r;
    for(int h=0;h<4;h++){
        W z=0;for(int j=0;j<6;j++)z|=W(row(m[3][j],h))<<(4*j);
        r.push_back(z);
    }
    auto possible=span(r);
    possible.push_back(1); // vanishes on a four-site set
    assert(escape(m,possible).size()==15);
    m[3]=m[2];
    assert(!all(m,4,7)&&!edge(m,ratios(m[2]),ratios(m[3])));
    for(auto &a:m)a.fill(I);
    assert(equations(m,5,7).size()==36);
    vector<Col> dummy;
    assert(!valid(m,0,dummy));
    cout<<"Controls passed (Cauchy, 15 survivors, duplicate, rank defect, singular forms)"<<endl;
}
int main(int argc,char**argv){
    int threads=argc>1?stoi(argv[1]):1;
    assert(threads>=1);
    init();controls();read();
    for(int g:{6,7}){
        vector<thread> workers;
        atomic<int> next{0};
        for(int i=0;i<threads;i++)workers.emplace_back([&]{
            for(;;){
                int id=next++;if(id>=(int)catalogue[g].size())return;
                const Data &d=catalogue[g][id];
                A m{};m[0].fill(I);m[1]=d.m;
                for(auto &r:d.rows){m[2]=r;assert(all(m,3,g));}
                if(g==6)check6(m,d);else check7(m,d);
            }
        });
        for(auto &p:workers)p.join();
        size_t rows=0,assign=0,edges=0,tris=0,mx=0;
        for(auto &d:catalogue[g]){
            rows+=d.rows.size();edges+=d.edges.size();tris+=d.tris.size();
            for(auto &s:d.solutions)for(auto &kv:s){assign++;mx=max(mx,kv.second.size());}
        }
        assert(rows>0);
        cout<<"Q"<<g<<" checked "<<rows<<" rows ";
        if(g==6){assert(assign&&mx>0);cout<<assign<<" assignments, max "<<mx<<endl;}
        else{assert(tris);cout<<edges<<" edges, "<<tris<<" triangles, all full rank"<<endl;}
    }
}
