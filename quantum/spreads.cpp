#include "mat4.hpp"
#include <algorithm>
#include <array>
#include <vector>
#include <map>
#include <cassert>
#include <fstream>
#include <iostream>
#include <chrono>
using namespace std;
using Set=array<Mat,9>; // zero, infinity (placeholder), identity, ...
using Map=array<Mat,4>;
int cls[65536],typ[65536];
vector<Mat> to_min[65536],cand;
void prepare(){
    init();
    int count=0;
    for(int a=0;a<65536;a++) if(inv[a]&&inv[a^I]){
        cand.push_back(a);
        if(cls[a]) continue;
        ++count;
        for(int s=1;s<65536;s++) if(inv[s]){
            Mat b=mul(mul(inv[s],a),s);
            cls[b]=a;
            to_min[b].push_back(s);
        }
    }
    for(Mat a:cand) {
        int k=min({cls[a],cls[a^I],cls[inv[a]],cls[inv[a]^I],cls[inv[a^I]],cls[inv[a^I]^I]});
        typ[a]=lower_bound(cand.begin(),cand.end(),k)-cand.begin();
    }
    map<int,int> ids;
    for(Mat a:cand){
        int k=typ[a];
        if(!ids.count(k)) ids[k]=ids.size();
        typ[a]=ids[k];
    }
    cerr<<"candidates "<<cand.size()<<" classes "<<count<<" types "<<ids.size()<<endl;
    assert(ids.size()<=8);
}
// Site x has block column [I;X] except the second, [0;I].
// L[k][x] is a projection killing k, evaluated at x.
pair<Set,Map> canon(const Set &p,int n){
    Mat L[9][9]={};
    for(int k=0;k<n;k++)for(int x=0;x<n;x++) if(x!=k)
        L[k][x]=(k==1||x==1)?I:p[x]^p[k];
    auto slope=[&](int a,int b,int c,int x)->Mat{
        return mul(mul(inv[L[a][c]],L[a][x]),mul(inv[L[b][x]],L[b][c]));
    };
    uint64_t color[9]={};
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++)for(int d=c+1;d<n;d++){
        uint64_t add=1ull<<(8*typ[slope(a,b,c,d)]);
        for(int x:{a,b,c,d}) color[x]+=add;
    }
    uint64_t order[9];
    copy_n(color,n,order);
    sort(order,order+n);
    Set best{};best[2]=I;best[3]=65535;
    Map witness{};
    for(int a=0;a<n;a++) if(color[a]==order[0])
    for(int b=0;b<n;b++) if(b!=a&&color[b]==order[1])
    for(int c=0;c<n;c++) if(c!=a&&c!=b&&color[c]==order[2]){
        Mat r[6];int len=0,least=65536;
        for(int x=0;x<n;x++) if(x!=a&&x!=b&&x!=c){
            Mat z=slope(a,b,c,x);
            r[len++]=z;
            least=min(least,cls[z]);
        }
        if(least>best[3]) continue;
        for(int d=0;d<len;d++) if(cls[r[d]]==least) for(Mat s:to_min[r[d]]){
            Set t{};t[2]=I;
            for(int i=0;i<len;i++) t[3+i]=mul(mul(s,r[i]),inv[s]);
            sort(t.begin()+3,t.begin()+n);
            if(t<best){
                best=t;
                Mat u=mul(s,inv[L[b][c]]),v=mul(s,inv[L[a][c]]);
                witness={mul(u,L[b][0]),mul(u,L[b][1]),mul(v,L[a][0]),mul(v,L[a][1])};
            }
        }
    }
    assert(best[3]!=65535);
    return {best,witness};
}
int main(int argc,char **argv){
    if(argc>2 || (argc==2 && (argv[1][0]<'4' || argv[1][0]>'9' || argv[1][1]))){
        cerr<<"Expected a site limit from 4 through 9"<<endl;
        return 2;
    }
    int limit=argc==2?argv[1][0]-'0':9;
    prepare();
    vector<Set> current={{0,0,I}};
    ofstream reps("reps.txt"),edges("maps.txt");
    reps.exceptions(ios::failbit|ios::badbit);edges.exceptions(ios::failbit|ios::badbit);
    for(int n=4;n<=limit;n++){
        auto start=chrono::steady_clock::now();
        map<Set,int> ids;
        vector<Set> next;
        size_t arcs=0;
        for(int id=0;id<int(current.size());id++){
            Set p=current[id];
            for(Mat x:cand){
                int i=3;while(i<n-1&&inv[x^p[i]])i++;
                if(i!=n-1)continue;
                p[i]=x;
                auto [q,w]=canon(p,n);
                auto [it,fresh]=ids.emplace(q,next.size());
                if(fresh){
                    reps<<n<<' '<<next.size();
                    for(int j=3;j<n;j++)reps<<' '<<q[j];
                    reps<<'\n';
                    next.push_back(q);
                }
                edges<<n<<' '<<id<<' '<<x<<' '<<it->second;
                for(auto z:w)edges<<' '<<z;
                edges<<'\n';arcs++;
            }
        }
        current.swap(next);reps.flush();edges.flush();
        cerr<<n<<" sites "<<arcs<<" maps "<<current.size()<<" reps "
            <<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" s"<<endl;
    }
    reps.close();edges.close();
}
