// mat4.hpp -- 4x4 binary (GF(2)) matrices packed in a uint16_t.
//
// Layout: row-major, low bit first.  Entry (row r, col c) is bit (r*4 + c),
// i.e. bit 0 = (0,0), bit 3 = (0,3), bit 4 = (1,0), ... bit 15 = (3,3).
// Identity is therefore 0x8421.

#ifndef MAT4_HPP
#define MAT4_HPP

#include <cstdint>

using Mat = std::uint16_t;
inline constexpr Mat I = 0x8421u;
inline Mat tr(Mat m) {
    unsigned v=0;
    for(int i=0;i<16;i++) v |= ((m>>i)&1)<<((i%4)*4+i/4);
    return v;
}
inline Mat inv[65536];
inline uint8_t action[65536][16];
inline Mat mul(Mat a,Mat b) {
    auto r=action[b];
    return r[a&15] | r[a>>4&15]<<4 | r[a>>8&15]<<8 | r[a>>12]<<12;
}
inline void init() {
    for(int x=0;x<65536;x++){
        for(int v=1;v<16;v++)
            action[x][v]=action[x][v&(v-1)]^((x>>(4*__builtin_ctz(v)))&15);
        Mat y=0;
        for(int v=1;v<16;v++){
            int w=action[x][v];
            if(w && !(w&(w-1))) y|=v<<(4*__builtin_ctz(w));
        }
        if(mul(y,x)==I) inv[x]=y;
    }
}
#endif
