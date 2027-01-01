#pragma once
#include <algorithm>
#include <cmath>

namespace tl::phys::photo {

// Dry-air mole fractions in ppb. O2 acts as the background reservoir.
// NO + O3 <=> NO2 + O2. In the reverse path NO2 photolysis releases
// one O atom, assumed to combine locally with O2 on the fast time scale.
struct Parcel {
    double no=0,no2=0,o3=0;
    double nitrogen() const { return no+no2; }
    double oxidant() const { return no2+o3; }
};

constexpr double dryMolarKg=.02897, molesPerKg=1.e-9/dryMolarKg;
constexpr double heatPerMole=198875.; // J per mol, engine NASA-7 database at 298.15 K

// IUPAC NOx24. Convert cm³ molecule⁻¹ s⁻¹ to ppb⁻¹ s⁻¹ using
// the model's dry reference mass, the same one used for transport.
inline double titrationRate(double kelvin,double dryKgM3){
    constexpr double molecules=6.02214076e23*molesPerKg/1.e6;
    return 2.07e-12*std::exp(-1400./std::clamp(kelvin,195.,310.))*molecules*dryKgM3;
}

// MCM J<4>, s^-1. The two-stream column supplies the local multiplier.
inline double clearRate(double cosine,double irradiance){
    if(!(cosine>0 && irradiance>0)) return 0.;
    const double mu=std::min(1.,cosine);
    return 1.165e-2*std::pow(mu,.244)*std::exp(-.267/mu)*(irradiance/1361.);
}

// Integrate dx/dt = k (N-x)(Ox-x) - J x for x=[NO2], with N and Ox
// fixed during the reaction. Rationalize the smaller root and evaluate
// the exponential displacement from it, including equal reactants at
// night (the repeated root). Return the net produced NO2, in ppb.
inline double react(Parcel& p,double k,double j,double dt){
    const double n=p.nitrogen(), ox=p.oxidant();
    if(!(dt>0) || n<=0 || ox<=0 || !(k>0 || j>0)) return 0.;
    const double a=k*(n+ox), b=k*(n-ox);
    const double gap=std::sqrt(b*b+j*(2*a+j));
    const double root=2*k*n*ox/(a+j+gap);
    const double offset=p.no2-root;
    const double lost=-std::expm1(-gap*dt);
    const double integral=gap>0 ? lost/gap : dt;
    const double x=std::clamp(root+offset*(1-lost)/(1-k*offset*integral),0.,std::min(n,ox));
    const double delta=x-p.no2;
    p={n-x,x,ox-x};
    return delta;
}

} // namespace tl::phys::photo
