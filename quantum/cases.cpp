#include "mat4.hpp"
#include <array>
#include <cassert>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>
using namespace std;
using Row=array<Mat,7>;
using U=uint64_t;
using Stack=array<Row,5>;
using Form=array<Mat,6>;
constexpr int bit(int x){return 1<<x;}
Mat alt[64];
void prepare(){
    init();
    for(int z=0;z<64;z++){
        int t=0;
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++)if(z&bit(t++))
            alt[z]|=bit(4*i+j)|bit(4*j+i);
    }
}
// Binary equations, eliminate low to high. Each dependent column gives one free variable.
struct System{
    U piv[64]{};
    void add(U x){
        while(x){
            int i=__builtin_ctzll(x);
            if(!piv[i]){piv[i]=x;break;}
            x^=piv[i];
        }
    }
    vector<U> kernel(int width)const{
        vector<U> K;
        for(int i=0;i<width;i++)if(!piv[i]){
            U x=1ull<<i;
            for(int j=i-1;j>=0;j--)if(__builtin_parityll(x&piv[j]))x|=1ull<<j;
            K.push_back(x);
        }
        return K;
    }
};
vector<U> off(const Stack&A,int t,int g){
    System eq;
    for(int a=0;a<t;a++)for(int b=0;b<a;b++){
        U r[16]{};
        for(int i=0;i<g;i++)for(int j=0;j<6;j++){
            Mat x=mul(mul(A[a][i],alt[bit(j)]),tr(A[b][i]));
            for(;x;x&=x-1)r[__builtin_ctz(x)]|=1ull<<(6*i+j);
        }
        for(U w:r)eq.add(w);
    }
    return eq.kernel(6*g);
}
Form decode(U u){
    Form K;
    for(int i=0;i<6;i++)K[i]=alt[(u>>(6*i))&63];
    return K;
}
bool valid(const Stack&A,const Form &K){
    for(Mat k:K)if(!inv[k])return false;
    for(int a=0;a<3;a++){
        Mat D=0;
        for(int i=0;i<6;i++)D^=mul(mul(A[a][i],K[i]),tr(A[a][i]));
        if(!inv[D])return false;
    }
    return true;
}
vector<U> enumerate(const vector<U>& V){
    vector<U> L={0};
    for(auto x:V){
        size_t n=L.size();
        for(size_t j=0;j<n;j++)L.push_back(L[j]^x);
    }
    return L;
}
vector<U> escape(const Stack&A,const Form&K){
    System eq;
    U B[12]{};
    for(int a=0;a<3;a++)for(int h=0;h<4;h++){
        int r=4*a+h;
        U w=0;B[r]=1ull<<r;
        for(int i=0;i<6;i++){
            Mat y=A[a][i];
            B[r]|=U(y>>(4*h)&15)<<(12+4*i);
            w|=U(mul(y,K[i])>>(4*h)&15)<<(4*i);
        }
        eq.add(w);
    }
    auto H=eq.kernel(24);assert(H.size()==12);
    auto Uset=enumerate(H);
    bool bad[4096]={};
    // For each J, solve for coefficients of H and of B that agree on J.
    for(int s=0;s<512;s++)if(__builtin_popcount(s)==4){
        System agree;
        for(int i=0;i<36;i++)if(s&bit(i/4)){
            U e=0;
            for(int j=0;j<12;j++){
                if((H[j]<<12)>>i&1)e|=bit(j);
                if(B[j]>>i&1)e|=bit(j+12);
            }
            agree.add(e);
        }
        for(U y:enumerate(agree.kernel(24)))bad[y&4095]=true;
    }
    assert(bad[0]);
    vector<U> out;
    for(int i=1;i<4096;i++)if(!bad[i])out.push_back(Uset[i]);
    sort(out.begin(),out.end());
    return out;
}
// All leading pivots are smaller square block minors, tested first.
bool minor(const Stack&A,int r,int s,int k){
    Mat v[4][4];
    for(int i=0;r;r&=r-1,i++){
        int a=__builtin_ctz(r);
        for(int j=0,c=s;c;c&=c-1,j++)v[i][j]=A[a][__builtin_ctz(c)];
    }
    for(int i=0;i<k;i++){
        Mat t=inv[v[i][i]];
        if(!t)return false;
        for(int j=i+1;j<k;j++){
            Mat w=mul(v[j][i],t);
            for(int h=i+1;h<k;h++)v[j][h]^=mul(w,v[i][h]);
        }
    }
    return true;
}
struct Test{int r,s,k;};
vector<Test> tests;
bool adjacent(Stack &A){
    for(auto p:tests)if(!minor(A,p.r,p.s,p.k))return false;
    return true;
}
struct Item{Row m;vector<Row> N;};
vector<Item> input[8];
void read(){
    int s,id;
    ifstream f("reps.txt"),h("rows.txt");
    while(f>>s>>id){
        Row m{I};
        for(int j=1;j<s-2;j++)f>>m[j];
        if(s>=8){assert(id==(int)input[s-2].size());input[s-2].push_back({m,{}});}
    }
    while(h>>s>>id){
        Row n{I};
        for(int j=1;j<s;j++)h>>n[j];
        input[s].at(id).N.push_back(n);
    }
    assert(f.eof()&&h.eof()&&!input[6].empty()&&!input[7].empty());
}
int main(){
    prepare();read();
    ofstream six("q6.txt"),good("assignments.txt"),seven("q7.txt"),pairs("edges.txt"),tri("triangles.txt");
    for(auto p:{&six,&good,&seven,&pairs,&tri})p->exceptions(ios::badbit|ios::failbit);
    Stack A{};A[0].fill(I);
    U total=0,fail=0;size_t mx=0;
    for(int id=0;id<(int)input[6].size();id++){
        auto &p=input[6][id];A[1]=p.m;
        int j=0;
        for(auto &row:p.N){
            A[2]=row;
            auto K=off(A,3,6);
            int hits=0;
            for(U u:enumerate(K))if(valid(A,decode(u))){
                auto X=escape(A,decode(u));
                good<<id<<' '<<j<<' '<<u<<' '<<X.size();
                for(U x:X)good<<' '<<x;
                good<<'\n';
                hits++;total++;mx=max(mx,X.size());fail+=X.size()>=15;
            }
            six<<id<<' '<<j++<<' '<<K.size()<<' '<<hits<<'\n';
        }
    }
    cerr<<"Q6 valid "<<total<<" max escape "<<mx<<" failures "<<fail<<endl;
    for(int k=2;k<=4;k++)for(int r=12;r<16;r++)if(__builtin_popcount(r)==k)
        for(int s=0;s<128;s++)if(__builtin_popcount(s)==k)tests.push_back({r,s,k});
    U E=0,T=0,F=0;
    for(int id=0;id<(int)input[7].size();id++){
        auto &p=input[7][id];A[1]=p.m;
        int n=p.N.size(),e=0,h=0;
        vector<vector<int>> back(n);
        for(int j=0;j<n;j++){
            A[3]=p.N[j];
            for(int i=0;i<j;i++){
                A[2]=p.N[i];
                if(!adjacent(A))continue;
                pairs<<id<<' '<<i<<' '<<j<<'\n';e++;
                for(int k:back[i])if(binary_search(back[j].begin(),back[j].end(),k)){
                    A[4]=p.N[k];
                    auto K=off(A,5,7);
                    tri<<id<<' '<<k<<' '<<i<<' '<<j<<' '<<K.size();
                    for(U x:K)tri<<' '<<x;
                    tri<<'\n';h++;F+=!K.empty();
                }
                back[j].push_back(i);
            }
        }
        E+=e;T+=h;seven<<id<<' '<<n<<' '<<e<<' '<<h<<'\n';
    }
    cerr<<"Q7 edges "<<E<<" triangles "<<T<<" failures "<<F<<endl;
    for(auto p:{&six,&good,&seven,&pairs,&tri})p->close();
    return fail||F;
}
