// Complete one-step extensions with explicit fusion witnesses.
#include "binary.h"
#include "files.h"
#include <iostream>
#include <map>
#include <ctime>
using namespace std;
using namespace bin;
constexpr int N=15;
using Frame=vector<M>; // site 0 horizontal, 1 vertical (placeholder 0), 2 diagonal
M orbit[65536], change[65536];
vector<M> central[65536];
int colour[65536];
void classes(){
    for(M a:good) if(!orbit[a]){
        for(M p:gl){
            M b=mul(mul(p,a),inv[p]);
            orbit[b]=a; change[b]=p;
            if(a==b) central[a].push_back(p);
        }
    }
    int next=0;
    for(M a:good) if(!colour[orbit[a]]){
        ++next;
        vector<M> stack={a};
        while(!stack.empty()){
            M b=orbit[stack.back()]; stack.pop_back();
            if(colour[b]) {require(colour[b]==next); continue;}
            colour[b]=next;
            stack.push_back(inv[b]); stack.push_back(I^b);
        }
    }
    for(M a:good) colour[a]=colour[orbit[a]];
    require(next<=4);
}
M slope_of(const Frame &s,int a,int b,int j){
    if(j==1) return I;
    return mul(a==1 ? I : s[j]^s[a], b==1 ? I : inv[s[j]^s[b]]);
}
using Sig=array<int,4>;
struct Set {
    Frame s;
    array<Sig,N> code{};
    explicit Set(Frame f):s(std::move(f)){
        int n=int(s.size());
        for(int a=0;a<n;++a) for(int b=a+1;b<n;++b)
            for(int c=b+1;c<n;++c) for(int d=c+1;d<n;++d){
                M x=mul(inv[slope_of(s,a,b,c)],slope_of(s,a,b,d));
                int k=colour[x]-1; require(k>=0);
                for(int j:{a,b,c,d}) ++code[j][k];
            }
    }
    vector<Sig> key() const {
        vector<Sig> out(code.begin(),code.begin()+s.size());
        sort(out.begin(),out.end());
        return out;
    }
};
struct Witness { int a,b,c; M p; };
// Source axes and I go to target sites a,b,c. p maps source slopes
// by conjugation to slopes in that normalized target.
bool iso(const Set& u,const Set& v,Witness& w){
    int n=int(u.s.size());
    M x=u.s[3];
    for(int a=0;a<n;++a) if(v.code[a]==u.code[0])
    for(int b=0;b<n;++b) if(a!=b && v.code[b]==u.code[1])
    for(int c=0;c<n;++c) if(c!=a && c!=b && v.code[c]==u.code[2]){
        M f=inv[slope_of(v.s,a,b,c)];
        array<M,N> t{};
        for(int j=0;j<n;++j) if(j!=a && j!=b) t[j]=mul(f,slope_of(v.s,a,b,j));
        for(int d=0;d<n;++d) if(v.code[d]==u.code[3] && orbit[t[d]]==orbit[x]){
            for(M z:central[orbit[x]]){
                M p=mul(mul(change[t[d]],z),inv[change[x]]);
                bool ok=true;
                for(int i=4;i<n && ok;++i){
                    M y=mul(mul(p,u.s[i]),inv[p]);
                    ok=find(t.begin(),t.begin()+n,y)!=t.begin()+n;
                }
                if(ok){w={a,b,c,p};return true;}
            }
        }
    }
    return false;
}
int main(int argc,char** argv){
    require(argc==3);
    int stop=stoi(argv[1]); require(4<=stop && stop<=N);
    string dir=argv[2];
    auto frames=checked_output(dir+"/frames.txt"), cover=checked_output(dir+"/cover.txt");
    setup(); classes();
    vector<Set> parents{Set({0,0,I})};
    frames<<"3 0 "<<I<<'\n';
    for(int n=4;n<=stop;++n){
        vector<Set> children;
        map<vector<Sig>,vector<int>> index;
        int attempts=0,checks=0;
        for(int h=0;h<int(parents.size());++h){
            auto &s=parents[h].s;
            for(M m:good){
                if(any_of(s.begin()+3,s.end(),[m](M v){return !inv[m^v];})) continue;
                ++attempts;
                Frame f=s; f.push_back(m);
                Set u(f); auto &bucket=index[u.key()];
                Witness w{0,1,2,I};
                int id=-1;
                for(int i:bucket){
                    ++checks;
                    if(iso(u,children[i],w)){id=i; break;}
                }
                if(id<0){
                    id=int(children.size()); bucket.push_back(id);
                    children.push_back(std::move(u));
                    frames<<n<<' '<<id;
                    for(int i=2;i<n;++i) frames<<' '<<f[i];
                    frames<<'\n';
                }
                cover<<n<<' '<<h<<' '<<m<<' '<<id<<' '<<w.a<<' '<<w.b<<' '<<w.c<<' '<<w.p<<'\n';
            }
        }
        cerr<<n<<" sites, "<<attempts<<" extensions, "<<children.size()<<" classes, "
            <<index.size()<<" keys, "<<checks<<" comparisons, "<<double(clock())/CLOCKS_PER_SEC<<"s\n";
        parents=std::move(children);
    }
    frames.close(); cover.close();
}
