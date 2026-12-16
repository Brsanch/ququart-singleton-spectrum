// PΓL transporters for normalized GF(16) arcs. Format in README.
#include <algorithm>
#include <cstdlib>
#include <array>
#include <cassert>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions required
#endif
int M[16][16],inv[16],fr[4][16],n,t;
const string alphabet="0123456789abcdef";
using List=array<int,12>;
using Matrix=array<List,6>;
struct Arc{
    Matrix G{};
    int grs;
    Arc(int kind,string s):grs(kind){
        assert(int(s.size())==t*(n-t));
        for(int i=0;i<t;i++){
            G[i][i]=1;
            for(int j=t;j<n;j++){
                int a=alphabet.find(s[i*(n-t)+j-t]);
                if(a<1 || a>=16 || ((!i || j==t) && a!=1)){
                    cerr<<"invalid normalized tail\n";exit(2);
                }
                G[i][j]=a;
            }
        }
    }
};
void prepare(){
    for(int a=0;a<16;a++)for(int b=0;b<16;b++){
        int x=a;
        for(int i=0;i<4;i++){
            if((b>>i)&1) M[a][b]^=x;
            x<<=1; if(x&16)x^=19;
        }
        if(M[a][b]==1)inv[a]=b;
    }
    for(int a=0;a<16;a++){
        int x=a;
        for(int e=0;e<4;e++){fr[e][a]=x;x=M[x][x];}
        assert(x==a && (!a || inv[a]));
    }
}
Matrix eliminate(Matrix A,const List& axes){
    for(int i=0;i<t;i++){
        int j=axes[i],k=i;
        while(k<t && !A[k][j])k++;
        assert(k<t);
        swap(A[i],A[k]);
        int c=inv[A[i][j]];
        for(int l=0;l<n;l++) A[i][l]=M[c][A[i][l]];
        for(int r=0;r<t;r++)if(r!=i){
            c=A[r][j];
            for(int l=0;l<n;l++) A[r][l]^=M[c][A[i][l]];
        }
    }
    return A;
}
struct Chart{
    List key{},order{},scale{};
};
// Given a basis B, normalize p to the diagonal, use h as the first
// axis, then sort the other axes by coordinates of q and sort the tail.
Chart chart(const Matrix& A,const List& B,int p,int q,int h,int e){
    Chart F;
    auto &s=F.scale,&o=F.order,&z=F.key;
    int index[16]{}; List value{};
    int u=1;
    o[0]=h;
    int pivot=inv[M[A[h][q]][inv[A[h][p]]]];
    for(int i=0;i<t;i++){
        int r=M[A[i][q]][inv[A[i][p]]];
        value[i]=fr[e][M[pivot][r]];
        assert(value[i] && !index[value[i]]);
        index[value[i]]=i+1;
        if(i!=h)o[u++]=i;
    }
    sort(o.begin()+1,o.begin()+t,[&](int a,int b){return value[a]<value[b];});
    int sig=0;
    List row=o;
    for(int i=0;i<t;i++){
        sig=sig*16+value[row[i]];
        o[i]=B[row[i]];
        s[B[i]]=fr[e][inv[A[i][p]]];
    }
    z[0]=sig;
    o[t]=p;o[t+1]=q;
    u=t+2;
    List digits{};
    for(int j=t;j<n;j++){
        int c=B[j],den=M[A[h][c]][inv[A[h][p]]];
        assert(den);
        s[c]=fr[e][den];
        if(c==p || c==q)continue;
        int d=0;
        for(int i=0;i<t;i++){
            int r=row[i];
            d=16*d+fr[e][M[M[A[r][c]][inv[A[r][p]]]][inv[den]]];
        }
        digits[c]=d;
        o[u++]=c;
    }
    assert(u==n);
    sort(o.begin()+t+2,o.begin()+n,[&](int a,int b){return digits[a]<digits[b];});
    for(int i=t+2;i<n;i++) z[i]=digits[o[i]];
    return F;
}
void emit(const vector<Arc>& arcs,int src,int dst,const Chart& F,const Chart& T,int e){
    List pi{};
    for(int i=0;i<n;i++) pi[F.order[i]]=T.order[i];
    // Check U G_j^sigma = scale[j] G'_{pi(j)} on every site.
    // The images of the first t source sites determine U.
    for(int j=0;j<n;j++)for(int r=0;r<t;r++){
        int x=M[F.scale[j]][arcs[dst].G[r][pi[j]]];
        for(int i=0;i<t;i++)
            x ^= M[M[F.scale[i]][arcs[dst].G[r][pi[i]]]][fr[e][arcs[src].G[i][j]]];
        assert(x==0);
    }
    cout<<src<<' '<<dst<<' '<<e<<' ';
    for(int j=0;j<n;j++)cout<<alphabet[pi[j]];
    cout<<' ';
    for(int j=0;j<n;j++)cout<<alphabet[F.scale[j]];
    cout<<'\n';
}
int main(int argc,char**argv){
    assert(argc==3);
    prepare(); n=stoi(argv[1]); t=stoi(argv[2]);
    assert(4<=t && t<=6 && n>=t+3 && n<=12);
    vector<Arc> arcs;
    string line;
    while(getline(cin,line)){
        istringstream input(line);
        string code; int dim,flag;
        assert(input>>dim>>flag>>code);
        if(dim==t)arcs.emplace_back(flag,code);
    }
    int m=arcs.size();
    assert(m>0 && cin.eof());
    List identity{};
    for(int i=0;i<n;i++)identity[i]=i;
    map<List,vector<int>> matches;
    vector<Chart> targets;
    for(int i=0;i<m;i++){
        targets.push_back(chart(arcs[i].G,identity,t,t+1,0,0));
        matches[targets.back().key].push_back(i);
    }
    vector<int> leader(m,-1),counts(m);
    for(int a=0;a<m;a++)if(leader[a]<0){
        int labeled=0;
        for(int mask=1;mask<(1<<n);mask++)if(__builtin_popcount(mask)==t){
            List B{};
            int u=0,v=t;
            for(int i=0;i<n;i++)B[(mask>>i&1)?u++:v++]=i;
            Matrix A=eliminate(arcs[a].G,B);
            for(int p=t;p<n;p++)for(int q=t;q<n;q++)if(p!=q)
            for(int h=0;h<t;h++)for(int e=0;e<4;e++){
                Chart F=chart(A,B,B[p],B[q],h,e);
                auto it=matches.find(F.key);
                if(it==matches.end())continue;
                for(int j:it->second){
                    assert(arcs[a].grs==arcs[j].grs);
                    if(leader[j]<0){leader[j]=a;labeled++;}
                    assert(leader[j]==a);
                    if(j==a || !counts[j])emit(arcs,a,j,F,targets[j],e);
                    counts[j]++;
                }
            }
        }
        assert(leader[a]==a);
        for(int j=0;j<m;j++)if(leader[j]==a)assert(counts[j]==counts[a]);
        cerr<<n<<" "<<t<<" leader "<<a<<" GRS "<<arcs[a].grs<<" cases "<<labeled<<" aut "<<counts[a]<<"\n";
    }
}
