// Independent g=4 check. Try all 28^4 form tuples, then fill the entire
// third row from its first two blocks and take actual 12-by-12 binary ranks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>
using namespace std;
using Four=array<int,4>;
constexpr int I=33825;
#define REQUIRE(x) do{if(!(x)) throw runtime_error("seven-site check "+to_string(__LINE__));}while(0)
int row(int m,int i){return (m>>(4*i))&15;}
int binary_rank(const int *v,int n){
    int p[16]{},r=0;
    for(int i=0;i<n;i++){
        int x=v[i];
        while(x&&p[__builtin_ctz(x)])x^=p[__builtin_ctz(x)];
        if(x){++r;p[__builtin_ctz(x)]=x;}
    }
    return r;
}
int rk(int m){
    int a[4];for(int i=0;i<4;i++)a[i]=row(m,i);
    return binary_rank(a,4);
}
int col(int m,int x){
    int a=0;
    for(int i=0;i<4;i++)a|=__builtin_parity(x&row(m,i))<<i;
    return a;
}
int gram(int a,int k,int b){
    int m=0;
    for(int j=0;j<4;j++){
        int x=col(k,row(b,j));
        for(int i=0;i<4;i++)m|=__builtin_parity(row(a,i)&x)<<(4*i+j);
    }
    return m;
}
bool unit[65536];
vector<int> forms;
int restrict3(int a,int i,int j,int k){
    return row(a,i)|(row(a,j)<<4)|(row(a,k)<<8);
}
struct Trial{
    Four m;
    // Pack the four graphs first, then the three axes.
    int old[12]{};
    vector<array<int,3>> triples;
    vector<int> second;
    explicit Trial(Four slopes):m(slopes){
        for(int a=0;a<8;a++){
            old[a]=1<<(16+a);
            for(int j=0;j<4;j++)old[a]|=row(a<4?I:m[j],a%4)<<(4*j);
        }
        for(int i=0;i<7;i++)for(int j=0;j<i;j++)for(int h=0;h<j;h++)
            triples.push_back({h,j,i});
        for(int z=0;z<65536;z++)if(unit[z]&&unit[z^I]&&unit[z^m[1]])second.push_back(z);
    }
    void verify(const Four& k, const array<int,4>& claim){
        int syndrome[4][16];
        for(int j=0;j<4;j++)for(int x=0;x<16;x++){
            int y=col(k[j],x);
            syndrome[j][x]=y|(col(m[j],y)<<4);
        }
        int tail[256];fill_n(tail,256,-1);
        for(int v=0;v<256;v++){
            int s=syndrome[2][v&15]^syndrome[3][v>>4];
            REQUIRE(tail[s]==-1);tail[s]=v;
        }
        int words[256];bool escapes[256]{};
        for(int u=0;u<256;u++){
            words[u]=u|(tail[syndrome[0][u&15]^syndrome[1][u>>4]]<<8);
            escapes[u]=true;
        }
        for(auto [a,b,c]:triples)if(c<6){
            int r[9];
            for(int i=0;i<8;i++)r[i]=restrict3(old[i],a,b,c);
            REQUIRE(binary_rank(r,8)==8);
            for(int u=0;u<256;u++)if(escapes[u]){
                r[8]=restrict3(words[u],a,b,c);
                escapes[u]=binary_rank(r,9)==9;
            }
        }
        array<int,4> answer{int(count(escapes,escapes+256,true)),0,0,0};
        for(int z:second){
            Four N{I,z,0,0};
            for(int j=0;j<4;j++){
                int w=words[(1<<j)|(row(z,j)<<4)];
                old[8+j]=w|(1<<(24+j));
                N[2]|=row(w,2)<<(4*j);N[3]|=row(w,3)<<(4*j);
            }
            if(!unit[N[2]]||!unit[N[3]])continue;
            bool ok=true;
            for(auto [a,b,c]:triples){
                int r[12];
                for(int i=0;i<12;i++)r[i]=restrict3(old[i],a,b,c);
                if(binary_rank(r,12)!=12){ok=false;break;}
            }
            if(!ok)continue;
            int D=0,s=0,t=0;
            for(int j=0;j<4;j++){
                D^=gram(N[j],k[j],N[j]);s^=gram(I,k[j],N[j]);t^=gram(m[j],k[j],N[j]);
            }
            REQUIRE(!s&&!t&&rk(D)%2==0);
            answer[1+rk(D)/2]++;
        }
        REQUIRE(answer==claim&&answer[3]==0);
    }
};
int main(int argc,char**argv){
    REQUIRE(argc==3);
    for(int x=0;x<65536;x++){
        unit[x]=rk(x)==4;
        if(unit[x]&&!(x&I)){
            bool symmetric=true;
            for(int a=0;a<4;a++)for(int b=0;b<a;b++)
                if(((row(x,a)>>b)^(row(x,b)>>a))&1)symmetric=false;
            if(symmetric)forms.push_back(x);
        }
    }
    REQUIRE(forms.size()==28);
    ifstream f(argv[1]),g(argv[2]);string s;
    REQUIRE(f&&getline(g,s)&&s=="id,K0,K1,K2,K3,escaping_vectors,rank0,rank2,rank4");
    int sites=0,active=0,total=0,legs=0;
    while(getline(f,s)){
        istringstream in(s);int n,id; REQUIRE(in>>n>>id);
        if(n!=6)continue;
        Four m{I};REQUIRE(id==sites++&&in>>m[1]>>m[2]>>m[3]);
        int off[4][28],d[4][28];
        for(int j=0;j<4;j++)for(int l=0;l<28;l++){
            off[j][l]=gram(m[j],forms[l],I);
            d[j][l]=gram(m[j],forms[l],m[j]);
        }
        Trial trial(m);
        int prior=total;
        for(int a=0;a<28;a++)for(int b=0;b<28;b++)for(int c=0;c<28;c++)for(int e=0;e<28;e++){
            if(off[0][a]^off[1][b]^off[2][c]^off[3][e])continue;
            if(!unit[forms[a]^forms[b]^forms[c]^forms[e]]||!unit[d[0][a]^d[1][b]^d[2][c]^d[3][e]])continue;
            Four k{forms[a],forms[b],forms[c],forms[e]};
            REQUIRE(getline(g,s));replace(s.begin(),s.end(),',',' ');
            istringstream record(s);int j;REQUIRE(record>>j&&j==id);
            for(int x:k)REQUIRE(record>>j&&j==x);
            array<int,4> answer;for(int&x:answer)REQUIRE(record>>x);
            record>>ws;REQUIRE(record.eof());
            trial.verify(k,answer);total++;legs+=answer[1]+answer[2]+answer[3];
        }
        active+=total!=prior;
    }
    g>>ws;REQUIRE(g.eof()&&f.eof()&&sites==341&&total>0&&legs>0);
    cout<<"g=4 frames "<<sites<<" active "<<active<<" assignments "<<total
        <<" geometric extensions "<<legs<<" nonsingular final axes 0\n";
}
