#pragma once
#include <cstdint>
#include <array>
#include <vector>
#include <stdexcept>
#include <algorithm>

namespace bin {
using M = uint16_t;
constexpr M I = 0x8421;
inline void require(bool b){ if (!b) throw std::runtime_error("invalid data or invariant"); }

// Column j occupies bits 4j..4j+3, row zero first.
inline int apply4(M a,int x) {
    int y=0;
    for (; x; x&=x-1) y^=a>>(4*__builtin_ctz(unsigned(x)));
    return y&15;
}
inline M pairs[65536][2][16];
inline M mul(M a, M b) {
    const auto &lo=pairs[a][0], &hi=pairs[a][1];
    return (lo[b&15]^hi[(b>>4)&15]) | ((lo[(b>>8)&15]^hi[b>>12])<<8);
}
inline M inv[65536];
inline std::vector<M> gl, good;
inline void setup(){
    for(int a=0;a<65536;++a){
        M b=0;
        for(int x=0;x<16;++x){
            int y=apply4(a,x);
            pairs[a][0][x]=y; pairs[a][1][x]=y<<4;
            if(y && !(y&(y-1))) b |= x<<(4*__builtin_ctz(unsigned(y)));
        }
        if(mul(a,b)==I) { inv[a]=b; gl.push_back(a); }
    }
    for(M a:gl) {
        require(mul(inv[a],a)==I);
        if(inv[a^I]) good.push_back(a);
    }
    require(gl.size()==20160);
}
}
