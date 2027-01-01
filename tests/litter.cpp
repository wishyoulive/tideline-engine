#include "render/litter.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
using namespace tl;

int main(){
    LitterMap a,repeat;
    constexpr int n=LitterMap::size;
    constexpr float nan=std::numeric_limits<float>::quiet_NaN();
    GroundCrown crowns[]={{.5f,.5f,2},{-511.5f,511.5f,6},{100,100,-2},{nan,0,1},{512,512,nan}};
    a.build(crowns,117);
    repeat.build(crowns,117);
    assert(a.offset==repeat.offset && a.pixels==repeat.pixels);
    auto at=[&](int x,int z){return a.pixels.at(n*(z+n/2)+x+n/2)[0];};
    assert(at(0,0)>=244 && at(0,0)>at(2,0) && at(2,0)>at(4,0) && !at(6,0));
    assert(at(-512,511)>=244 && !at(511,511) && !at(-512,-512) && !at(100,100));
    std::array<GroundCrown,2> overlap{{{.5f,.5f,2},{.5f,.5f,2}}};
    repeat.build(overlap,117);
    assert(repeat.pixels[n*n/2+n/2][0]>at(0,0));
    size_t off=0;
    for(unsigned i=0;i<LitterMap::levels;++i){
        const int width=n>>i;
        assert(a.offset[i]==off);
        size_t marked=0;
        double dx=0,dy=0,pigment=0;
        for(int j=0;j<width*width;++j){
            const auto& p=a.pixels.at(off+j);
            const auto& q=repeat.pixels.at(off+j);
            for(int c=1;c<4;++c) assert(p[c]==q[c]);
            marked+=p[3]!=0;
            pigment+=p[3]/255.;
            dx+=p[1]/255.-.5;
            dy+=p[2]/255.-.5;
            if(i){
                auto base=a.offset[i-1]+4*width*(j/width)+2*(j%width);
                for(int c=0;c<4;++c){
                    auto *s=a.pixels.data()+base;
                    int expected=(s[0][c]+s[1][c]+s[2*width][c]+s[2*width+1][c]+2)/4;
                    assert(p[c]==expected);
                }
            }
        }
        const double area=width*width;
        std::printf("%d x %d  coverage %.3f  mean %.3f  bias (%.4f %.4f)\n",
                    width,width,marked/area,pigment/area,dx/area,dy/area);
        assert(std::abs(dx/area)<.008 && std::abs(dy/area)<.008);
        assert(pigment/area>.045 && pigment/area<.38);
        if(!i) assert(marked/area>.12 && marked/area<.75);
        off+=width*width;
    }
    assert(a.pixels.size()==off);
    repeat.build(crowns,118);
    int changed=0;
    for(int i=0;i<n*n;++i){
        assert(a.pixels[i][0]==repeat.pixels[i][0]);
        changed+=a.pixels[i][3]!=repeat.pixels[i][3];
    }
    assert(changed>n*n/5);
}
