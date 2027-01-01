// The shader's scalar ray geometry against independent vector refraction.
#include "../shaders/caustic_math.slangh"
#include "render/radiometry.h"
#include <cassert>
#include <cmath>
#include <cstdio>
#include <numbers>

using namespace tl::optics;

// Sun in the XY plane. Project the actual intersection of the Snell ray
// with a flat bed onto a test direction (x,z) in its tangent plane.
double land(double mu, double n, double depth, double x, double z, double slope) {
    const double cosine=1/std::sqrt(1+slope*slope);
    const double nx=-slope*x*cosine, nz=-slope*z*cosine;
    const double h=std::sqrt(1-mu*mu);
    const double i=h*nx+mu*cosine;
    const double k=i/n-std::sqrt(1-(1-i*i)/(n*n));
    const double tx=-h/n+k*nx, ty=-mu/n+k*cosine, tz=k*nz;
    return depth*(tx*x+tz*z)/-ty;
}

int main(){
    constexpr double tau=2*std::numbers::pi;
    const double fresh=tl::radiometry::seaIndex(18,0,550);
    const double marine=tl::radiometry::seaIndex(18,35,550);
    assert(marine>fresh);
    assert(slopeBend(1,1,1,marine)>slopeBend(1,1,1,fresh));
    double maxError=0;
    for(double n:{1.0,fresh,marine}) for(double mu:{.03,.25,.65,.95,1.0}){
        const double b=std::sqrt(1-(1-mu*mu)/(n*n));
        const double beta=std::sqrt(1-mu*mu)/(n*b);
        for(double depth:{.02,.3,1.,5.}) for(int j=0;j<16;++j){
            double x=std::cos(j*tau/16), z=std::sin(j*tau/16);
            double a=land(mu,n,depth,x,z,1e-5), c=land(mu,n,depth,x,z,-1e-5);
            double response=slopeBend(depth,mu,b,n)*(1+beta*beta*x*x);
            maxError=std::max(maxError,std::abs((a-c)/2e-5-response));
        }
    }
    std::printf("Maximum ray differential error %.8g m per unit slope\n",maxError);
    assert(maxError<3e-6);
    for(float slope:{-.15f,0.f,.25f}){
        float distance=bedRayLength(.62f,.86f,slope);
        assert(std::abs(distance*(.86f+slope)-.62f)<1e-6f);
    }
    assert(bedRayLength(.62f,.86f,-.86f)<1.2f);
    assert(beamVariance(0,1,marine,.012,.00465,0)==0);
    float solar=beamVariance(.7,.8,marine,0,.00465,0);
    assert(beamVariance(.7,.8,marine,.012,.00465,0)>solar);
    assert(beamVariance(.7,.8,marine,0,.0093,0)==4*solar);
    // Displace the centre of a small source along each tangent axis.
    // A uniform disc has per-axis angular variance R^2/4. Refract
    // independent rays to check the isotropic mean of both axes.
    for(double mu:{.05,.44,.82,1.0}){
        double theta=std::acos(mu), eps=1e-5, radius=.00465;
        double b=std::sqrt(1-(1-mu*mu)/(marine*marine));
        auto point=[&](double pitch,double lateral,double index){
            double x=std::sin(pitch)*std::cos(lateral)/index;
            double z=std::sin(lateral)/index;
            return 1.4*(lateral==0 ? x : z)/std::sqrt(1-x*x-z*z);
        };
        double dx=(point(theta+eps,0,marine)-point(theta-eps,0,marine))/(2*eps);
        double dz=(point(theta,eps,marine)-point(theta,-eps,marine))/(2*eps);
        double dn=(point(theta,0,marine+eps)-point(theta,0,marine-eps))/(2*eps);
        double expected=(dx*dx+dz*dz)*radius*radius/8+dn*dn*.012*.012/24;
        double estimate=beamVariance(1.4f,b,marine,.012f,radius,0);
        assert(std::abs(estimate-expected)<expected*1e-5);
    }
    assert(focusedFlux(0,0)==1);
    // Crossed waves from small deviations through geometric folds.
    for(double a:{.015,.3,1.,3.}){
        double sum=0;
        double b=0.67*a;
        for(int i=0;i<128;++i) for(int j=0;j<128;++j){
            double c=a*std::sin(i*tau/128)+b*std::cos(j*tau/128);
            double gain=focusedFlux(c,.5*(a*a+b*b));
            assert(gain>=.25 && gain<4.);
            sum+=gain;
        }
        assert(std::abs(sum/(128*128)-1)<1e-6);
    }
    std::puts("PASS refracted ray, tilted bed, solar footprint and mean flux");
}
