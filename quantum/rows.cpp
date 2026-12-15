#include "mat4.hpp"
#include <array>
#include <vector>
#include <cassert>
#include <iostream>
#include <fstream>
#include <thread>
#include <algorithm>
#include <atomic>
#include <chrono>
using namespace std;
using Row=array<Mat,7>;
using Word=uint64_t;
struct Domain{
    vector<Mat> values;
    int w;
    vector<Word> test;
    const Word *allow(Mat x)const{return test.data()+x*w;}
};
Domain d[5];
int cat[65536];
Mat basis[65536];
void prepare(){
    init();
    int k=0;
    for(int a=1;a<65536;a++) if(inv[a] && inv[a^I]&&!basis[a]){
        assert(k<5);
        Domain &v=d[k];
        for(int s=1;s<65536;s++) if(inv[s]){
            Mat b=mul(mul(inv[s],a),s);
            basis[b]=s;cat[b]=k;
            if(inv[s^I]&&inv[s^a])v.values.push_back(s);
        }
        v.w=(v.values.size()+63)/64;
        v.test.resize(65536*v.w);
        for(int x=0;x<65536;x++) for(int i=0;i<(int)v.values.size();i++)
            if(inv[x^v.values[i]])v.test[x*v.w+i/64]|=1ull<<(i%64);
        k++;
    }
}
struct Solver {
    int g;
    Row m,n;
    Mat factor[7][7][7];
    struct Column {
        int w;
        vector<Mat> values;
        vector<Word> pairMask[7];
    } col[7];
    int pos[7];
    size_t count[8]{};
    vector<Row> rows;
    Mat intercept(int i,int j,int k){
        return n[i]^mul(n[i]^n[j],factor[i][j][k]);
    }
    void setup(){
        n[0]=I;
        for(int k=1;k<g;k++){
            Mat s=basis[m[k]],t=inv[s]; assert(s);
            auto &D=d[cat[m[k]]];auto &c=col[k];
            c.w=D.w;
            for(auto z:D.values)c.values.push_back(mul(mul(t,z),s));
            for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)
                factor[i][j][k]=mul(inv[m[i]^m[j]],m[i]^m[k]);
            auto mask=[&](Mat x){return D.allow(mul(mul(s,x),t));};
            for(int j=1;j<k;j++){
                auto &v=c.pairMask[j];
                v.resize(c.w*col[j].values.size());
                int off=0;
                Mat ratio=mul(inv[m[j]],m[k]);
                for(Mat z:col[j].values){
                    n[j]=z;
                    auto a=mask(z),b=mask(mul(z,ratio)),f=mask(intercept(0,j,k));
                    for(int h=0;h<c.w;h++)v[off++]=a[h]&b[h]&f[h];
                }
            }
        }
    }
    void extend(int k){
        count[k]++;
        if(k==g){rows.push_back(n);return;}
        const auto &c=col[k];
        const Word *p[7];
        for(int j=1;j<k;j++)p[j]=c.pairMask[j].data()+pos[j]*c.w;
        for(int h=0;h<c.w;h++){
            Word z=p[1][h];
            for(int j=2;j<k;j++)z&=p[j][h];
            while(z){
                int u=64*h+__builtin_ctzll(z);z&=z-1;
                Mat x=c.values[u];
                bool ok=true;
                for(int i=1;i<k-1&&ok;i++)for(int j=i+1;j<k;j++)
                    if(!inv[x^intercept(i,j,k)]){ok=false;break;}
                if(ok){n[k]=x;pos[k]=u;extend(k+1);}
            }
        }
    }
    void solve(){
        setup();
        for(int i=0;i<(int)col[1].values.size();i++){
            n[1]=col[1].values[i];pos[1]=i;extend(2);
        }
        sort(rows.begin(),rows.end());
    }
};
struct Task{int g,id;Row m;vector<Row> rows;array<size_t,8> counts;};
int main(int argc,char**argv){
    int limit=argc>2?stoi(argv[2]):100000,threads=argc>1?stoi(argv[1]):1;
    auto start=chrono::steady_clock::now();
    prepare();
    vector<Task> tasks;
    ifstream f("reps.txt");
    int n,id;
    while(f>>n>>id){
        Task t{};t.g=n-2;t.id=id;t.m[0]=I;
        for(int i=1;i<t.g;i++)f>>t.m[i];
        if(n>=8&&id<limit)tasks.push_back(t);
    }
    assert(!tasks.empty());
    atomic<int> next{0};
    vector<thread> pool;
    for(int i=0;i<threads;i++)pool.emplace_back([&]{
        for(;;){
            int j=next++;
            if(j>=(int)tasks.size())break;
            Task &t=tasks[j];
            Solver sol{};sol.m=t.m;sol.g=t.g;sol.solve();
            copy_n(sol.count,8,t.counts.begin());t.rows.swap(sol.rows);
        }
    });
    for(auto &p:pool)p.join();
    ofstream out("rows.txt"),counts("prefix.txt");
    out.exceptions(ios::failbit|ios::badbit);counts.exceptions(ios::failbit|ios::badbit);
    for(int g:{6,7}){
        size_t maxr=0,total=0,active=0;int reps=0;
        for(const Task &t:tasks)if(t.g==g){
            counts<<g<<' '<<t.id;
            for(int j=2;j<=g;j++)counts<<' '<<t.counts[j];
            counts<<'\n';reps++;
            maxr=max(maxr,t.rows.size());total+=t.rows.size();active+=!t.rows.empty();
            for(auto &r:t.rows){
                out<<g<<' '<<t.id;
                for(int i=1;i<g;i++)out<<' '<<r[i];
                out<<'\n';
            }
        }
        cerr<<g<<" reps "<<reps<<" active "<<active<<" rows "<<total<<" max "<<maxr<<endl;
    }
    out.close();counts.close();
    cerr<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<" s"<<endl;
}
