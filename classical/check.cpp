// Standalone certificate checker. No generator headers, data tables or hash assumptions.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
#include <string>
#include <ctime>
using namespace std;
using Mat=unsigned;
using List=vector<Mat>;
using Row=array<Mat,13>;
constexpr Mat one=33825;
#define CHECK(x) do { if(!(x)) throw runtime_error("check failed at line " + to_string(__LINE__)); } while(false)
Mat iv[65536], ord[65536];
uint8_t image[65536][16];
List units;
Mat prod(Mat a,Mat b){
    auto v=image[a];
    return v[b&15] + 16*v[b>>4&15] + 256*v[b>>8&15] + 4096*v[b>>12];
}
void matrices(){
    for(Mat m=0;m<65536;++m){
        auto t=image[m];
        for(unsigned bit=1,j=0;j<4;++j,bit*=2)
            for(unsigned x=0;x<bit;++x) t[bit+x]=t[x]^((m>>(4*j))&15);
        if(find(t+1,t+16,0)!=t+16) continue;
        units.push_back(m);
        Mat y=one;
        do {iv[m]=y; y=prod(m,y); ++ord[m];} while(y!=one);
    }
    CHECK(units.size()==20160);
}
void endfile(ifstream& f){f>>ws; CHECK(f.eof() && !f.bad());}
int getnum(ifstream& f,int bound){
    int x; CHECK(f>>x && 0<=x && x<bound); return x;
}
using Level=vector<List>;
Level level[16];
// index 1 is vertical, other sites are graphs, including the zero graph
bool fits(const List& s,Mat x){
    for(Mat y:s) if(!iv[x^y]) return false;
    return true;
}
void readframes(const string& dir){
    ifstream f(dir+"/frames.txt"); CHECK(f);
    while((f>>ws).peek()!=EOF){
        int n=getnum(f,16); CHECK(n>=3);
        CHECK(getnum(f,1000000)==int(level[n].size()));
        List s{0,0};
        for(int i=2;i<n;++i){
            Mat x=getnum(f,65536); CHECK(fits(s,x)); s.push_back(x);
        }
        CHECK(s[2]==one); level[n].push_back(s);
    }
    endfile(f); CHECK(level[3].size()==1);
}
// Divide a target by its a,b axes and normalize c using the input of c
// as common coordinates on both axes. p maps from standard to these coordinates.
List normalize(const List& s,int a,int b,int c,Mat& p){
    auto quotient=[&](int i,int j)->Mat{return i==1 || j==1 ? one : s[i]^s[j];};
    Mat left=iv[quotient(a,c)],right=quotient(b,c);
    p=prod(iv[right],p);
    List slopes;
    for(int j=0;j<int(s.size());++j) if(j!=a && j!=b){
        Mat x=prod(iv[quotient(b,j)],right);
        slopes.push_back(prod(left,prod(quotient(a,j),x)));
    }
    return slopes;
}
bool sends(const List& s,const List& slopes,Mat p){
    for(size_t j=2;j<s.size();++j){
        Mat x=prod(prod(p,s[j]),iv[p]);
        if(find(slopes.begin(),slopes.end(),x)==slopes.end()) return false;
    }
    return true;
}
void coverage(const string& dir){
    ifstream f(dir+"/cover.txt"); CHECK(f);
    for(int n=4;n<=15;++n){
        vector<bool> used(level[n].size());
        int count=0;
        for(int h=0;h<int(level[n-1].size());++h){
            auto s=level[n-1][h];
            for(Mat x:units) if(fits(s,x)){
                if(getnum(f,16)!=n || getnum(f,1000000)!=h || Mat(getnum(f,65536))!=x)
                    throw runtime_error("Missing or out-of-order extension");
                int id=getnum(f,int(used.size())); used[id]=true;
                int a=getnum(f,n),b=getnum(f,n),c=getnum(f,n);
                CHECK(a!=b && b!=c && a!=c);
                Mat p=getnum(f,65536); CHECK(iv[p]);
                auto slopes=normalize(level[n][id],a,b,c,p);
                s.push_back(x); CHECK(sends(s,slopes,p)); s.pop_back(); ++count;
            }
        }
        CHECK(find(used.begin(),used.end(),false)==used.end());
        cout<<"sites "<<n<<" extensions "<<count<<" frames "<<used.size()<<endl;
    }
    endfile(f);
}
// A different invariant: for each ordered root triple, tabulate the orders
// of the remaining normalized slopes. Break collisions by all 20160 bases.
using Profile=uint64_t;
Profile profile(const List& slopes){
    Profile v=0;
    for(Mat x:slopes) {CHECK(ord[x]>0 && ord[x]<=15); v+=uint64_t(1)<<(4*ord[x]);}
    return v;
}
template<class F> void triples(const List& t,F visit){
    int n=int(t.size());
    for(int a=0;a<n;++a) for(int b=0;b<n;++b) if(a!=b)
    for(int c=0;c<n;++c) if(c!=a && c!=b){
        Mat p=one; visit(normalize(t,a,b,c,p));
    }
}
void separation(){
    unsigned collisions=0;
    vector<List> bases(65536);
    Mat last=0;
    for(int n=4;n<=15;++n){
        map<vector<Profile>,vector<int>> groups;
        for(int i=0;i<int(level[n].size());++i){
            auto& s=level[n][i];
            vector<Profile> key;
            triples(s,[&](const List& t){key.push_back(profile(t));});
            sort(key.begin(),key.end());
            auto& ids=groups[key];
            for(int j:ids){
                ++collisions;
                if(s[3]!=last){
                    last=s[3];
                    for(auto& b:bases) b.clear();
                    for(Mat p:units) bases[prod(prod(p,last),iv[p])].push_back(p);
                }
                Profile root=profile(List(s.begin()+2,s.end()));
                triples(level[n][j],[&](const List& t){
                    if(profile(t)==root)
                        for(Mat x:t) for(Mat p:bases[x]) CHECK(!sends(s,t,p));
                });
            }
            ids.push_back(i);
        }
    }
    cout<<"separated, tied pairs "<<collisions<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
}
// Direct column elimination over F2 on a selected block square.
template<int K>
bool square(const array<const Row*,K>& rows,const array<int,K>& cols){
    unsigned basis[16]{};
    for(int j:cols) for(int bit=0;bit<4;++bit){
        unsigned y=0;
        for(int r=0;r<K;++r) y|=(((*rows[r])[j]>>(4*bit))&15)<<(4*r);
        for(;;){
            if(!y) return false;
            int p=__builtin_ctz(y);
            if(!basis[p]) { basis[p]=y; break; }
            y^=basis[p];
        }
    }
    return true;
}
const Row ones=[](){Row r;r.fill(one);return r;}();
struct Option {Mat x,y,z;};
Option option(Mat x,Mat a){
    return {x,prod(x,iv[a]),prod(x^one,iv[a^one])};
}
bool linked(const Option& u,const Option& v){
    return iv[u.x^v.x] && iv[u.y^v.y] && iv[u.z^v.z];
}
// Join domains by the three pair constraints through the axes and diagonal.
// Directly eliminate every remaining triple of non-diagonal columns.
vector<Row> grow(const Row& a,int j,const vector<Row>& prior){
    vector<Row> out;
    if(prior.empty()) return out;
    vector<Option> candidates;
    for(Mat x:units) if(iv[x^one] && iv[x^a[j]]) candidates.push_back(option(x,a[j]));
    if(j==1){
        for(auto v:candidates) out.push_back(Row{one,v.x});
        return out;
    }
    vector<Option> match;
    Mat last=0;
    for(auto b:prior){
        if(last!=b[1]){
            last=b[1]; match.clear();
            auto u=option(last,a[1]);
            for(auto v:candidates) if(linked(u,v)) match.push_back(v);
        }
        for(auto v:match){
            bool ok=true;
            for(int i=2;i<j && ok;++i) ok=linked(option(b[i],a[i]),v);
            b[j]=v.x;
            for(int i=1;i<j && ok;++i) for(int h=1;h<i && ok;++h)
                ok=square<3>({&ones,&a,&b},{h,i,j});
            if(ok) out.push_back(b);
        }
    }
    return out;
}
bool pair_ok(const Row& a,const Row& b,const Row& c,int g){
    for(int i=1;i<g;++i) if(!iv[b[i]^c[i]]) return false;
    for(int i=0;i<g;++i) for(int j=0;j<i;++j){
        if(!square<2>({&b,&c},{j,i})) return false;
        for(int k=0;k<j;++k){
            if(!square<3>({&ones,&b,&c},{k,j,i}) || !square<3>({&a,&b,&c},{k,j,i})) return false;
            for(int l=0;l<k;++l) if(!square<4>({&ones,&a,&b,&c},{l,k,j,i})) return false;
        }
    }
    return true;
}
void lifts(const string& dir){
    ifstream rows(dir+"/rows.txt"), edges(dir+"/edges.txt"), table(dir+"/counts.csv");
    CHECK(rows && edges && table);
    string line; CHECK(getline(table,line) && line=="g,id,rows,edges,triangles");
    vector<Row> prefix[14]; prefix[1].push_back(Row{one});
    Row prev{};
    for(int g=8;g<=13;++g){
        int total=0,pairs=0,tris=0,positive=0;
        for(int id=0;id<int(level[g+2].size());++id){
            const auto& f=level[g+2][id];
            Row a{}; copy(f.begin()+2,f.end(),a.begin());
            int j=1;
            while(j<g && a[j]==prev[j]) ++j;
            for(;j<g;++j) prefix[j+1]=grow(a,j,prefix[j]);
            prev=a;
            const auto& v=prefix[g]; int n=int(v.size());
            auto head=to_string(g)+","+to_string(id)+",";
            vector<pair<int,int>> graph;
            for(int r=0;r<n;++r){
                CHECK(getnum(rows,16)==g && getnum(rows,1000000)==id && getnum(rows,n)==r);
                for(int k=0;k<g;++k) CHECK(Mat(getnum(rows,65536))==v[r][k]);
                for(int s=0;s<r;++s) if(pair_ok(a,v[s],v[r],g)){
                    CHECK(getnum(edges,16)==g && getnum(edges,1000000)==id);
                    CHECK(getnum(edges,n)==s && getnum(edges,n)==r);
                    graph.emplace_back(s,r);
                }
            }
            sort(graph.begin(),graph.end());
            int t=0;
            for(auto [x,y]:graph) for(auto [u,z]:graph)
                if(y==u && binary_search(graph.begin(),graph.end(),make_pair(x,z))) ++t;
            CHECK(getline(table,line) && line==head+to_string(n)+","+to_string(graph.size())+","+to_string(t));
            positive+=(n>0);total+=n; pairs+=int(graph.size());tris+=t;
        }
        cout<<"g "<<g<<" nonempty "<<positive<<" vertices "<<total<<" edges "<<pairs
            <<" triangles "<<tris<<" cpu "<<double(clock())/CLOCKS_PER_SEC<<endl;
    }
    endfile(rows); endfile(edges); endfile(table);
}
int main(int argc,char** argv){
    try{
        CHECK(argc==2);
        matrices();
        readframes(argv[1]);
        coverage(argv[1]);
        separation();
        lifts(argv[1]);
        cout<<"PASS"<<endl;
    } catch(const exception& e){
        cerr<<e.what()<<endl;return 1;
    }
}
