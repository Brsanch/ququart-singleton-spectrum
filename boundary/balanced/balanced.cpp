// Enumerate balanced systematic arrays from the g=6 lifts of v1.0.0.
// Usage: balanced PUBLIC_ROOT >cases.tsv     (diagnostics on stderr)
// In audit mode export the graph and pre-filter cliques in the supplied scratch directory.
// Input convention: bit 4*i+j gives entry (i,j) of a binary block.
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
static_assert(numeric_limits<unsigned>::digits == 32);
using Mat = uint16_t;
constexpr Mat I = 0x8421;
using Row = array<Mat, 6>;
using Grid = array<Row, 6>;
void require(bool ok, const char* reason) {
    if (!ok) throw runtime_error(reason);
}
bool full(const unsigned *rows, int dimension) {
    unsigned pivots[24]{};
    for (int i=0; i<dimension; ++i) {
        unsigned x=rows[i];
        while (x) {
            int b=31-__builtin_clz(x);
            if (!pivots[b]) { pivots[b]=x; break; }
            x^=pivots[b];
        }
        if (!x) return false;
    }
    return true;
}
Mat mul(Mat x, Mat y) {
    Mat z=0;
    for (int i=0; i<4; ++i)
        for (int j=0; j<4; ++j)
            if (x & (1u<<(4*i+j))) z^=((y>>(4*j))&15u)<<(4*i);
    return z;
}
bool unit[65536];
vector<unsigned> masks[7];
void initialize() {
    for (unsigned x=0; x<65536; ++x) {
        unsigned rows[4]{};
        for (int j=0; j<4; ++j) rows[j]=(x>>(4*j))&15;
        unit[x]=full(rows,4);
    }
    require(count(unit,unit+65536,true)==20160,"wrong GL order");
    for (unsigned m=1; m<64; ++m) masks[__builtin_popcount(m)].push_back(m);
}
bool minor_ok(const Grid& a, unsigned rows, unsigned cols) {
    unsigned packed[24]{};
    int width=0;
    for (; rows; rows&=rows-1) {
        const Row& r=a[__builtin_ctz(rows)];
        unsigned shift=0;
        for (unsigned c=cols; c; c&=c-1) {
            unsigned block=r[__builtin_ctz(c)];
            for (int i=0; i<4; ++i) packed[width+i]|=((block>>(4*i))&15)<<shift;
            shift+=4;
        }
        width+=4;
    }
    return full(packed,width);
}
bool all_minors(const Grid& a,int height,unsigned required=0) {
    for (int k=1;k<=height;++k) for (unsigned rows:masks[k]) {
        if (rows>=(1u<<height)) break;
        if ((rows & required)!=required) continue;
        for (unsigned cols:masks[k]) if (!minor_ok(a,rows,cols)) return false;
    }
    return true;
}
// The first two rows and each single extra row have already been checked.
// The 2x2 minors on both extra rows and columns 0,j reduce to X_j+Y_j.
bool adjacent(Grid& a,const Row& x,const Row& y) {
    for (int j=1;j<6;++j) if (!unit[x[j]^y[j]]) return false;
    a[2]=x; a[3]=y;
    return all_minors(a,4,12);
}
// Compress each of the 70 tests involving both extra rows to a single
// 4x4 difference. First eliminate the 0, 1 or 2 selected base rows on the
// leading columns. The remaining two blocks u,v of a row give u^{-1}v.
Mat inverse[65536];
void prepare_inverse() {
    for (int x=0;x<65536;++x) {
        unsigned m[4];
        for (int i=0;i<4;++i) m[i]=((x>>(4*i))&15)|(16u<<i);
        bool ok=true;
        for (int j=0;j<4;++j) {
            int k=j;
            while (k<4 && !(m[k]&(1u<<j))) ++k;
            if (k==4) { ok=false; break; }
            swap(m[j],m[k]);
            for (k=0;k<4;++k) if (j!=k && (m[k]&(1u<<j))) m[k]^=m[j];
        }
        require(ok==unit[x],"two invertibility tests disagree");
        if (ok) {
            for (int i=0;i<4;++i) inverse[x]|=(m[i]>>4)<<(4*i);
            require(mul(x,inverse[x])==I,"bad inverse");
        }
    }
}
using Profile=array<Mat,70>;
Profile profile(const Row& m,const Row& y) {
    Profile a{};
    int p=0;
    auto put=[&](Mat u,Mat v) {
        require(unit[u] && unit[v],"singular residual block");
        a[p++]=mul(inverse[u],v);
    };
    Row one{}; one.fill(I);
    const Row* bases[]={&one,&m};
    auto reduce=[](const Row& x,const Row& z,int i) {
        Row residual{};
        Mat factor=mul(z[i],inverse[x[i]]);
        for (int j=i+1;j<6;++j) residual[j]=z[j]^mul(factor,x[j]);
        return residual;
    };
    for (int i=0;i<6;++i) for (int j=i+1;j<6;++j) put(y[i],y[j]);
    for (auto base:bases) for (int i=0;i<4;++i) {
        Row yy=reduce(*base,y,i);
        for (int j=i+1;j<6;++j) for (int k=j+1;k<6;++k) put(yy[j],yy[k]);
    }
    for (int i=0;i<3;++i) {
        Row mm=reduce(one,m,i), yy=reduce(one,y,i);
        for (int j=i+1;j<4;++j) {
            Row z=reduce(mm,yy,j);
            for (int k=j+1;k<6;++k) for (int l=k+1;l<6;++l) put(z[k],z[l]);
        }
    }
    require(p==70,"profile shape");
    return a;
}
bool fast(const Profile& a,const Profile& b) {
    for (size_t r=0;r<a.size();++r) if (!unit[a[r]^b[r]]) return false;
    return true;
}
// 0: no common scalar field. 1: scalar, reciprocal rank above two.
// 2: scalar, reciprocal rank two.
int classify(const Grid& a) {
    vector<Mat> field{0};
    auto add=[&](Mat x) {
        if (find(field.begin(),field.end(),x)!=field.end()) return true;
        size_t n=field.size();
        if (n==16) return false;
        for (size_t i=0;i<n;++i) field.push_back(field[i]^x);
        return true;
    };
    for (const auto& r:a) for (auto v:r) if (!add(v)) return 0;
    // Close under products. The cardinality forces the answer in a field model:
    // six distinct nonzero slopes cannot fit into the subfield of order four.
    for (size_t i=0;i<field.size();++i) for (size_t j=0;j<=i;++j) {
        Mat x=field[i], y=field[j];
        if (mul(x,y)!=mul(y,x) || !add(mul(x,y))) return 0;
    }
    if (field.size()!=16) return 0;
    for (auto x:field) if (x && !unit[x]) return 0;
    Grid b{};
    for (int i=0;i<6;++i) for (int j=0;j<6;++j) {
        for (Mat y:field) if (mul(a[i][j],y)==I) b[i][j]=y;
        require(b[i][j]!=0,"missing inverse");
    }
    require(b[1][1]!=I,"reciprocal rank below two");
    for (int i=2;i<6;++i) for (int j=2;j<6;++j)
        if (mul(b[1][1]^I,b[i][j]^I)!=mul(b[i][1]^I,b[1][j]^I)) return 1;
    return 2;
}
struct Frame { Row slope; vector<Row> vertices; };
vector<Frame> frames;
void load(const string& base) {
    ifstream reps(base+"/quantum/reps.txt"), rows(base+"/quantum/rows.txt");
    require(reps.good() && rows.good(),"cannot open quantum inputs");
    string line;
    int g,v;
    size_t prev=0;
    while (getline(reps,line)) {
        istringstream in(line);
        require(bool(in>>g>>v),"bad frame line");
        if (g!=8) continue;
        require(v>=0 && size_t(v)==frames.size(),"nonconsecutive frame ID");
        Frame f{};
        f.slope[0]=I;
        for (int j=1;j<6;++j) require(bool(in>>f.slope[j]),"bad slope");
        in>>ws; require(in.eof(),"trailing slope data");
        frames.push_back(f);
    }
    require(reps.eof() && frames.size()==9372,"incomplete frame data");
    size_t count6=0;
    while (getline(rows,line)) {
        istringstream in(line);
        require(bool(in>>g>>v) && (g==6||g==7),"bad vertex line");
        if (g!=6) continue;
        require(v>=0 && size_t(v)<frames.size() && size_t(v)>=prev,"bad frame ID");
        prev=v;
        Row r{I};
        for (int j=1;j<6;++j) require(bool(in>>r[j]),"bad vertex");
        in>>ws; require(in.eof(),"trailing vertex data");
        auto& list=frames[v].vertices;
        require(list.empty()||list.back()<r,"vertex disorder");
        list.push_back(r); ++count6;
    }
    require(rows.eof() && count6==80931,"incomplete vertices");
}
int main(int argc,char **argv) try {
    require(argc==2 || (argc==4 && string(argv[2])=="--audit"),"expected PUBLIC_ROOT [--audit SCRATCH]");
    bool audit=argc==4;
    ofstream edge_file, clique_file;
    if (audit) {
        string dir=argv[3];
        edge_file.open(dir+"/edges6");
        clique_file.open(dir+"/cliques6");
        require(edge_file && clique_file,"cannot open graph records");
    }
    initialize(); prepare_inverse(); load(argv[1]);
    long long pairs=0,edges=0,triangles=0,cliques=0;
    array<long long,3> totals{};
    int nonempty=0;
    for (int f=0;f<int(frames.size());++f) {
        Grid grid{};
        grid[0].fill(I); grid[1]=frames[f].slope;
        require(all_minors(grid,2),"invalid base");
        const auto& v=frames[f].vertices;
        int n=int(v.size());
        if (!n) continue;
        ++nonempty;
        for (const auto& x:v) {
            grid[2]=x;
            require(all_minors(grid,3,4),"invalid vertex");
        }
        vector<Profile> profiles;
        for (const auto& x:v) profiles.push_back(profile(grid[1],x));
        vector<vector<int>> fw(n);
        long long e0=edges, c0=cliques;
        for (int i=0;i<n;++i) for (int j=i+1;j<n;++j) {
            ++pairs;
            bool ok=fast(profiles[i],profiles[j]);
            if (audit || ok) require(adjacent(grid,v[i],v[j])==ok,"edge test mismatch");
            if (ok) {
                if (audit) edge_file<<f<<' '<<i<<' '<<j<<'\n';
                fw[i].push_back(j); ++edges;
            }
        }
        array<long long,3> passed{};
        for (int i=0;i<n;++i) for (int j:fw[i]) {
            vector<int> common;
            set_intersection(fw[i].begin(),fw[i].end(),fw[j].begin(),fw[j].end(),back_inserter(common));
            triangles+=common.size();
            for (int k:common) for (int l:fw[k]) {
                if (!binary_search(common.begin(),common.end(),l)) continue;
                ++cliques;
                if (audit) clique_file<<f<<' '<<i<<' '<<j<<' '<<k<<' '<<l<<'\n';
                grid[2]=v[i]; grid[3]=v[j]; grid[4]=v[k]; grid[5]=v[l];
                if (!all_minors(grid,6)) continue;
                int type=classify(grid);
                ++passed[type]; ++totals[type];
                cout<<f<<'\t'<<i<<'\t'<<j<<'\t'<<k<<'\t'<<l;
                for (const auto& r:grid) for (Mat b:r) cout<<'\t'<<b;
                cout<<'\n';
            }
        }
        if (c0!=cliques) cerr<<"frame "<<f<<" edges "<<edges-e0<<" cliques "<<cliques-c0
            <<" nonlinearizable "<<passed[0]<<" scalar nonGRS "<<passed[1]<<" GRS "<<passed[2]<<'\n';
    }
    if (audit) {
        edge_file.close(); clique_file.close();
        require(edge_file && clique_file,"graph export failed");
    }
    cout.flush(); require(cout.good(),"output write failed");
    cerr<<"nonempty "<<nonempty<<" pairs "<<pairs<<" edges "<<edges
        <<" triangles "<<triangles<<" cliques "<<cliques
        <<" nonlinearizable "<<totals[0]<<" scalar nonGRS "<<totals[1]<<" GRS "<<totals[2]<<'\n';
    return 0;
} catch (const exception& e) { cerr<<e.what()<<'\n'; return 1; }
