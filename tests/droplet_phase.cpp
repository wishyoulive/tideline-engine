#include "physics/engine/droplet_phase.h"
#include "physics/engine/spectral_rt.h"
#include "physics/engine/weather3d.h"
#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>

using namespace tl::phys;
using D=DropletPhase;

// Nine angles force the scalar path. A doubled angular grid crosses
// the block boundary and finishes with a scalar tail.
static void recurrence(){
    for(double r:{8.e-9,4.e-7,1.e-5,4.7e-5,1.e-4}){
        for(auto m:{srt::cplx(1.33,0),srt::cplx(1.8,0.07)}){
            const auto a=srt::mieAngular(r,536.e-9,m,9);
            const auto b=srt::mieAngular(r,536.e-9,m,17);
            const auto c=srt::mieAngular(r,536.e-9,m,129);
            auto close=[](auto x,auto y){
                return std::abs(x-y)<1.e-11*std::max(1.,std::abs(x));
            };
            for(int i=0;i<9;++i){
                assert(close(a.S1[i],b.S1[2*i]) && close(a.S1[i],c.S1[16*i]));
                assert(close(a.S2[i],b.S2[2*i]) && close(a.S2[i],c.S2[16*i]));
            }
        }
    }
}

int main(){
    recurrence();
    const auto start=std::chrono::steady_clock::now();
    const auto& lut=D::table();
    const auto elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start);
    assert(&D::table()==&lut);
    assert(D::asymmetry(0)==.85 && D::asymmetry(-1)==.85);
    assert(D::asymmetry(.1e-6)==D::asymmetry(1.e-6));
    assert(D::asymmetry(64.e-6)==D::asymmetry(.01));
    double error=0,asymError=0;
    for(int j=0;j<D::radii;++j){
        const auto* row=lut.data()+j*D::angles;
        assert(std::abs(D::asymmetry(std::exp2(j*.25)*1.e-6)-row[0][3])<1.e-10);
        if(j>0){
            const double midpoint=D::asymmetry(std::exp2((j-.5)*.25)*1.e-6);
            assert(std::abs(midpoint-.5*(double(row[0][3])+row[-D::angles][3]))<1.e-10);
        }
        for(int k=0;k<D::angles;++k){
            for(auto v:row[k]) assert(std::isfinite(v) && v>0);
            assert(row[k][3]==row[0][3]);
        }
        // Integrate with independent angular midpoints, including the
        // interpolation used between texel centres on the GPU.
        for(int c=0;c<3;++c){
            double sum=0;
            constexpr int steps=32768;
            for(int i=0;i<steps;++i){
                const double u=(i+.5)/steps, x=(D::angles-1)*u;
                const int k=int(x);
                const double f=x-k;
                const double p=(1-f)*row[k][c]+f*row[k+1][c];
                sum+=p*std::sin(srt::kPi*u);
            }
            const double mass=2*srt::kPi*srt::kPi*sum/steps;
            error=std::max(error,std::abs(1-mass));
        }
        // Independent size quadrature on a higher resolution grid.
        if(j%4==0){
            const double r=std::exp2(j*.25)*1.e-6;
            srt::PSD psd;
            psd.kind=srt::PSDKind::Gamma;
            psd.alpha=w3d::cloudShape-1;
            psd.r0M=r/(w3d::cloudShape+2);
            psd.rMinM=.125e-6;
            psd.rMaxM=256.e-6;
            double avg=0;
            for(double lambda:D::wavelengths){
                const auto air=srt::refractiveIndex(srt::Material::Air,lambda).n;
                const auto m=srt::complexRefractiveIndex(srt::Material::Water,lambda)/air;
                const auto stats=srt::polydisperseMie(psd,lambda,m,air,320);
                assert(std::abs(stats.effectiveRadiusM/r-1)<.0001);
                avg+=stats.g/3.;
            }
            asymError=std::max(asymError,std::abs(avg-row[0][3]));
            std::printf("Effective radius %.2f um, asymmetry %.6f vs %.6f\n",r*1.e6,row[0][3],avg);
        }
    }
    std::printf("Lookup generation %.3f ms, normalization error %.8g, max asymmetry error %.6g\n",
                elapsed.count(),error,asymError);
    assert(error<2.e-7 && asymError<.012);
    auto back=[](int row,int deg){
        return D::table()[D::angles*row+std::lround(deg*(D::angles-1)/180.)][1];
    };
    assert(back(20,140)>5*back(20,120));
    assert(back(20,140)>2*back(4,140));
    assert(back(20,180)>back(20,160));
    std::puts("PASS droplet spectra, angular power and single-sphere recurrence");
}
