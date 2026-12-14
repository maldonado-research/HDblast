// C++17. Propagate two lattice Green columns. See direct.md for the indexing.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct Ray { double r, p; };
inline Ray inc(Ray a, double d, Ray b) { return {a.r+d*b.r,a.p+d*b.p}; }
inline Ray rhs(Ray a,const double *s) {
    const double w=1/a.r, m=s[2]*w*w;
    return {(1+a.r*a.r-m)/(2*s[1]),(a.r+m*w)*a.p/s[1]};
}
struct Weight { double diag, side; };
}

extern "C" int impulse(int M,double h,double dx,const double *samples,
                       const double *c,const double *drive,double *out,
                       double *limits,int flat,int full) {
    // For each i retain A(i,j-1) times the old field and the field itself.
    // Adjacent doubles are the two temporal channels. One spare halo index.
    const int K=2*M+2, stride=2*K;
    std::vector<double> v((M+1)*stride),av((M+1)*stride);
    std::vector<double> south(stride);
    std::vector<Weight> a(M+1);
    std::fill(out,out+(M+1)*stride,0.);
    double jmax=0, vmax=0, margin=1;
    for(int j=1;j<=M;++j) {
        const double *s=samples+6*j;
        Ray u{s[0],s[0]*s[0]*s[1]};
        for(int i=j;i>=0;--i) {
            s=samples+6*i;
            if(!flat && i<j) {
                Ray f=rhs(u,s+6),g=rhs(inc(u,-h/2,f),s+3);
                Ray b=rhs(inc(u,-h/2,g),s+3),d=rhs(inc(u,-h,b),s);
                u.r-=h*(f.r+2*g.r+2*b.r+d.r)/6;
                u.p-=h*(f.p+2*g.p+2*b.p+d.p)/6;
                if(!(u.r>3.6 && u.r<4.7 && u.p>0)) return 1;
            }
            double J=1,V=0;
            if(!flat) {
                const double r2=u.r*u.r;
                J=u.p/(s[1]*r2);
                V=J*(3.75*r2-.25+2.25*s[2]/r2);
            }
            jmax=std::max(jmax,J);
            vmax=std::max(vmax,V);
            const double side=J*h*h/(8*dx*dx), diag=1-2*side-h*h*V/8;
            margin=std::min(margin,1+diag-2*side);
            if(!(margin>0 && J>0 && V>=0)) return 2;
            a[i]={diag,side};
        }
        std::fill(south.begin(),south.end(),0.);
        for(int i=1;i<=j;++i) {
            double *w=v.data()+i*stride;
            double *p=av.data()+i*stride;
            const double *left=p-stride;
            // Even reflection about the angular impulse. The other endpoint
            // lies outside the entire graph of dependencies.
            const int stop=full?2*(K-1):2*(i+j+1);
            if(i<j) {
                for(int k=0;k<stop;++k) {
                    const double old=w[k];
                    w[k]=left[k]+p[k]-south[k];
                    south[k]=old;
                }
            } else {
                const double den=1-h*c[j]/2, prev=1-h*c[j-1]/2;
                if(!(den>0)) return 3;
                for(int k=0;k<stop;++k) w[k]=(2*left[k]-prev*south[k])/den;
                for(int m=0;m<2;++m)
                    w[m]+=h*(drive[2*j+m]+drive[2*j-2+m])/(2*den);
                std::copy(w,w+stop,out+j*stride);
            }
            // Apply the side operator at the new point for later cells.
            const auto [mid,edge]=a[i];
            for(int k=0;k<2;++k) p[k]=mid*w[k]+2*edge*w[k+2];
            for(int k=2;k<stop;++k) p[k]=mid*w[k]+edge*(w[k-2]+w[k+2]);
        }
    }
    limits[0]=jmax; limits[1]=vmax; limits[2]=margin;
    return 0;
}
