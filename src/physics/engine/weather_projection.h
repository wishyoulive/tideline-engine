#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <span>

namespace tl::phys::w3d::detail {

// The live weather grid has a flat floor and horizontally periodic layers.
// Its reference density varies only with height. Diagonalize the horizontal
// difference operator and solve one vertical tridiagonal system per mode.
struct PeriodicProjection {
    static constexpr int side=8, plane=side*side, count=plane*side;
    using Field=std::array<double,count>;

    // The normalized real Hartley transform is symmetric and self-inverse.
    // Each row has the same difference eigenvalue as its Fourier mode.
    struct Basis {
        double row[side][side], eigen[side];
        Basis(){
            for(int m=0;m<side;++m){
                const double a=2*std::numbers::pi*m/side;
                eigen[m]=2-2*std::cos(a);
                for(int i=0;i<side;++i)
                    row[m][i]=(std::cos(a*i)+std::sin(a*i))/std::sqrt(double(side));
            }
        }
        void transform(const Field& in,Field& out) const {
            // Transpose each layer as we go. Two passes transform both axes.
            for(int k=0;k<count;k+=plane) for(int j=0;j<side;++j) for(int m=0;m<side;++m){
                double sum=0;
                for(int i=0;i<side;++i) sum+=row[m][i]*in[k+j*side+i];
                out[k+m*side+j]=sum;
            }
        }
    };

    // Solve div(rho grad(phi)) = rhs. Only publish a candidate that passes
    // the original stencil's residual test. Otherwise preserve the warm start.
    static bool solve(std::span<const double> rho,double dx,double dy,double dz,
                      std::span<const double> rhs,std::span<double> phi,double tol,double& residual){
        if(rho.size()!=side || rhs.size()!=count || phi.size()!=count) return false;
        static const Basis basis;
        const double ix=1/(dx*dx),iy=1/(dy*dy),iz=1/(dz*dz);
        double z[side+1]{}; // zero flux at the floor and lid
        for(int k=1;k<side;++k) z[k]=0.5*(rho[k]+rho[k-1])*iz;

        double mean=0, norm2=0;
        for(double v:rhs) mean+=v;
        mean/=count;
        Field x,tmp;
        for(int i=0;i<count;++i){
            x[i]=mean-rhs[i];
            norm2+=x[i]*x[i];
        }
        if(norm2<1e-48){
            std::fill(phi.begin(),phi.end(),0.);
            residual=0;
            return true;
        }
        basis.transform(x,tmp);
        basis.transform(tmp,x);
        for(int m=0;m<plane;++m){
            const double lambda=ix*basis.eigen[m%side]+iy*basis.eigen[m/side];
            // Only the horizontal mean has a constant null mode. Pin its
            // first layer during elimination, then restore zero mean pressure.
            const int start=m==0 ? 1 : 0;
            if(m==0) x[0]=0;
            double upper[side]{};
            for(int k=start;k<side;++k){
                const int c=k*plane+m;
                double pivot=rho[k]*lambda+z[k]+z[k+1];
                if(k>0){
                    pivot-=z[k]*upper[k-1];
                    x[c]+=z[k]*x[c-plane];
                }
                if(!(pivot>0)) return false;
                upper[k]=z[k+1]/pivot;
                x[c]/=pivot;
            }
            for(int k=side-2;k>=start;--k)
                x[k*plane+m]+=upper[k]*x[(k+1)*plane+m];
        }
        double gauge=0;
        for(int c=0;c<count;c+=plane) gauge+=x[c];
        for(int c=0;c<count;c+=plane) x[c]-=gauge/side;
        basis.transform(x,tmp);
        basis.transform(tmp,x);

        double error2=0;
        for(int k=0;k<side;++k) for(int j=0;j<side;++j) for(int i=0;i<side;++i){
            const int c=k*plane+j*side+i;
            const double left=x[i ? c-1 : c+side-1], right=x[i+1<side ? c+1 : c-side+1];
            const double south=x[j ? c-side : c+plane-side], north=x[j+1<side ? c+side : c-plane+side];
            double lap=rho[k]*(ix*((left-x[c])+(right-x[c]))+iy*((south-x[c])+(north-x[c])));
            if(k>0) lap+=z[k]*(x[c-plane]-x[c]);
            if(k+1<side) lap+=z[k+1]*(x[c+plane]-x[c]);
            const double r=lap-(rhs[c]-mean);
            error2+=r*r;
        }
        const double relative=std::sqrt(error2/norm2);
        if(!(relative<=tol)) return false;
        std::copy(x.begin(),x.end(),phi.begin());
        residual=relative;
        return true;
    }
};

} // namespace tl::phys::w3d::detail
