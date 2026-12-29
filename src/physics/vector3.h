#pragma once
namespace tl::phys {

// Shared by geodesy and the electromagnetic and orbital kernels.
struct Vec3 {
    double x=0, y=0, z=0;
    constexpr Vec3()=default;
    constexpr Vec3(double X,double Y,double Z):x(X),y(Y),z(Z){}
};

} // namespace tl::phys
