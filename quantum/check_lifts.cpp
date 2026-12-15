#include <cstdint>
#include <cstdlib>
#include <string>
// Standalone verifier. No search headers. Work with maps of points.
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <map>
#include <set>
#include <chrono>
#include <thread>
#include <atomic>
#include <cassert>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using M=uint16_t;
using List=array<M,9>;
constexpr M unit=33825;
uint8_t val[65536][16];
M undo[65536],shuffleMask[16][65536];
vector<M> eligible;
M pack(int a,int b,int c,int d){
    int x[4]={a,b,c,d},r=0;
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)r|=((x[j]>>i)&1)<<(4*i+j);
    return r;
}
M prod(M a,M b){
    return pack(val[a][val[b][1]],val[a][val[b][2]],val[a][val[b][4]],val[a][val[b][8]]);
}
void setup(){
    for(int m=0;m<65536;m++){
        int seen=0,pre[16]{};
        for(int x=0;x<16;x++){
            int y=0;
            for(int i=0;i<4;i++)y|=__builtin_parity((m>>(4*i))&x)<<i;
            val[m][x]=y;seen|=1<<y;pre[y]=x;
            if(m)shuffleMask[x][m]=shuffleMask[x][m&(m-1)]|(1<<(__builtin_ctz(m)^x));
        }
        if(seen==65535)undo[m]=pack(pre[1],pre[2],pre[4],pre[8]);
    }
    for(int m=0;m<65536;m++)if(undo[m]&&undo[m^unit])eligible.push_back(m);
    assert(eligible.size()==5824&&prod(unit,unit)==unit);
}
int point(const List &p,int i,int v){
    return i==1?v<<4:v|(val[p[i]][v]<<4);
}
struct Arrow{
    int parent; M x;
    int source[9]{}; M pull[9]{};
};
struct Rep{
    List p{0,0,unit};
    vector<Arrow> from;
    vector<List> rows;
};
vector<Rep> level[10];
void coverage(){
    ifstream f("reps.txt"),c("maps.txt");
    int n,i;
    level[3].emplace_back();
    while(f>>n>>i){
        assert(n>=4&&n<=9&&i==(int)level[n].size());
        Rep q;
        for(int j=3;j<n;j++)assert(f>>q.p[j]);
        bool used[256]{};
        for(int j=0;j<n;j++)for(int v=1;v<16;v++){
            int z=point(q.p,j,v);assert(!used[z]);used[z]=true;
        }
        level[n].push_back(q);
    }
    assert(f.eof());
    for(n=4;n<=9;n++){
        int links=0;
        for(i=0;i<(int)level[n-1].size();i++){
            List p=level[n-1][i].p;
            for(M x:eligible){
                bool ok=true;
                for(int j=3;j<n-1;j++)if(!undo[p[j]^x])ok=false;
                if(!ok)continue;
                p[n-1]=x;
                int nn,ii,xx,k; M a,b,d,e;
                if(!(c>>nn>>ii>>xx>>k>>a>>b>>d>>e) || nn!=n || ii!=i || xx!=x){
                    cerr<<"Missing or out-of-order extension at "<<n<<' '<<i<<' '<<x<<endl;
                    exit(EXIT_FAILURE);
                }
                Rep &q=level[n].at(k);
                Arrow h{};h.parent=i;h.x=x;
                int perm=0;
                for(int j=0;j<n;j++){
                    int y[16]={};
                    int target=-1;
                    for(int v=1;v<16;v++){
                        int z=point(p,j,v),u=z&15,w=z>>4;
                        int l=val[a][u]^val[b][w],r=val[d][u]^val[e][w];
                        if(v==1){
                            if(l==0)target=1;
                            else for(int s=0;s<n;s++)if(s!=1&&val[q.p[s]][l]==r)target=s;
                            assert(target>=0);
                        }
                        int t=target==1?r:l;
                        assert(t&&point(q.p,target,t)==l+16*r);
                        y[t]=v;
                    }
                    for(int v=1;v<16;v++)assert(y[v]);
                    h.source[target]=j;
                    h.pull[target]=pack(y[1],y[2],y[4],y[8]);
                    perm|=1<<target;
                }
                // Two distinct sites span the ambient space, as do their images.
                assert(perm==(1<<n)-1);
                q.from.push_back(h);links++;
            }
        }
        for(auto &q:level[n])assert(!q.from.empty());
        cout<<n<<" sites "<<links<<" verified arrows "<<level[n].size()<<" targets"<<endl;
    }
    c>>ws;assert(c.eof());
}
// Project the new site to each pair of earlier sites. U,V are the two
// coefficient maps computed by exhaustive decoding of the 256 points.
struct Split{int i,j;M U,V;};
vector<Split> splits(const List&p,int n){
    vector<Split> out;
    for(int i=0;i<n-1;i++)for(int j=i+1;j<n-1;j++){
        int a[256]{},b[256]{};
        for(int u=0;u<16;u++)for(int v=0;v<16;v++){
            int z=point(p,i,u)^point(p,j,v);a[z]=u;b[z]=v;
        }
        auto coeff=[&](int *t){
            return pack(t[point(p,n-1,1)],t[point(p,n-1,2)],t[point(p,n-1,4)],t[point(p,n-1,8)]);
        };
        out.push_back({i,j,coeff(a),coeff(b)});
    }
    return out;
}
void lift(Rep &q,int n){
    auto &parents=level[n-1];
    auto size=[&](const Arrow &a){return parents[a.parent].rows.size();};
    const Arrow &h=*min_element(q.from.begin(),q.from.end(),
        [&](const Arrow&a,const Arrow&b){return size(a)<size(b);});
    const Rep &p=parents[h.parent];
    List m=p.p;m[n-1]=h.x;
    auto pairs=splits(m,n);
    for(List N:p.rows){
        M allow[16];fill_n(allow,16,65535);
        for(auto s:pairs){
            M forbidden=prod(N[s.i],s.U)^prod(N[s.j],s.V);
            for(int z=1;z<16;z++)allow[z]&=~(1<<val[forbidden][z]);
        }
        // Enumerate columns. An image chosen for a basis vector simultaneously
        // fixes all sums involving it and only earlier basis vectors.
        int image[16]{};
        auto dfs=[&](auto &&self,int b)->void{
            if(b==16){
                N[n-1]=pack(image[1],image[2],image[4],image[8]);
                List R{};
                for(int i=0;i<n;i++)R[i]=prod(N[h.source[i]],h.pull[i]);
                for(int i=2;i<n;i++)R[i]^=R[0]^prod(R[1],q.p[i]);
                R[0]=R[1]=0;M t=undo[R[2]];assert(t);
                for(int i=2;i<n;i++)R[i]=prod(t,R[i]);
                q.rows.push_back(R);
                return;
            }
            M choices=allow[b];
            for(int i=1;i<b&&choices;i++)choices&=shuffleMask[image[i]][allow[b+i]];
            for(;choices;choices&=choices-1){
                int y=__builtin_ctz(choices);
                for(int i=0;i<b;i++)image[b+i]=image[i]^y;
                self(self,2*b);
            }
        };
        dfs(dfs,1);
    }
    sort(q.rows.begin(),q.rows.end());
    assert(adjacent_find(q.rows.begin(),q.rows.end())==q.rows.end());
}
int main(int argc,char **argv){
    if(argc>3 || (argc==3 && (argv[2][0]<'4' || argv[2][0]>'9' || argv[2][1]))){
        cerr<<"Expected a site limit from 4 through 9"<<endl;
        return 2;
    }
    int threads=argc>1?stoi(argv[1]):1,stop=argc==3?argv[2][0]-'0':9;
    if(threads<1) return 2;
    auto t=chrono::steady_clock::now();
    setup();coverage();
    level[3][0].rows.push_back({0,0,unit});
    ifstream in("rows.txt");
    for(int n=4;n<=stop;n++){
        atomic<int> next{0};
        vector<thread> pool;
        for(int i=0;i<threads;i++)pool.emplace_back([&]{
            for(;;){
                int k=next++;if(k>=(int)level[n].size())break;
                lift(level[n][k],n);
            }
        });
        for(auto &worker:pool)worker.join();
        size_t total=0;
        for(int k=0;k<(int)level[n].size();k++){
            const auto &v=level[n][k].rows;
            total+=v.size();
            if(n>=8)for(auto &r:v){
                int g,id;assert(in>>g>>id);assert(g==n-2&&id==k);
                for(int j=3;j<n;j++){int x;assert(in>>x);assert(x==r[j]);}
            }
        }
        cout<<n<<" sites "<<total<<" lifts "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<" s"<<endl;
        level[n-1].clear();
    }
    if(stop==9){in>>ws;assert(in.eof());cout<<"Labeled row lists agree"<<endl;}
}
