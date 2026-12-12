// Sixth-order split evolution of a finite Dirac band, called by current.py.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using std::vector;
using std::sqrt;

struct Mode { double b, m, w, x, y, z; };

// Rotate about h=(m,0,b+a) and integrate the projected current over this step.
// The diagonal [4/4] Pade approximant for exp(i theta) preserves spin length.
static double turn(vector<Mode>& modes, double a, double dt, int exact) {
    double sum=0;
    for(auto& p : modes) {
        const double h=p.b+a, w2=p.m*p.m+h*h, w=sqrt(w2);
        const double u=p.m/w, v=h/w;
        const double par=u*p.x+v*p.z, orth=u*p.z-v*p.x;
        const double t=dt*w, t2=t*t;
        const double re=1+t2*(-3./7+t2/105), im=t*(1-t2*2./21);
        const double den=2/(re*re+im*im);
        const double sn=exact ? std::sin(2*t) : den*re*im;
        const double loss=exact ? 1-std::cos(2*t) : den*im*im;
        const double cs=1-loss;
        const double xx=cs*orth+sn*p.y;
        sum+=p.w*(dt*v*(1+par)+u*(sn*orth+loss*p.y)/(2*w));
        p.y=cs*p.y-sn*orth;
        p.x=u*par-v*xx;
        p.z=v*par+u*xx;
    }
    return sum;
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int count,steps,exact;
    double a,Z;
    if(!(std::cin>>count>>steps>>exact>>a>>Z) || count<=0 || steps<=0 || Z<=0) return 2;
    vector<Mode> modes(count);
    for(auto& p:modes){
        if(!(std::cin>>p.b>>p.m>>p.w)) return 3;
        const double h=p.b+a, norm=sqrt(p.m*p.m+h*h);
        p.x=-p.m/norm; p.y=0; p.z=-h/norm;
    }
    double offset=0,external=0,work=0;
    auto drift=[&](double dt,double e,double integral){
        a+=(offset*dt+integral)/Z;
        work+=(offset+.5*(e+external))*(e-external)/Z;
        external=e;
    };
    std::cout<<std::setprecision(17);
    for(int i=0;i<steps;i++) {
        for(int l=0;l<8;l++) {
            double dt,b,I,h;
            if(!(std::cin>>dt>>b>>I>>h)) return 4;
            drift(dt,b,I);
            if(l<7) offset-=turn(modes,a,h,exact);
        }
        double matter=0, norm=0, j=0;
        for(auto& p:modes) {
            const double h=p.b+a,w=sqrt(h*h+p.m*p.m);
            // (w/2)|R+hhat|² avoids directly subtracting the vacuum energy.
            const double dx=p.x+p.m/w, dz=p.z+h/w;
            matter+=p.w*(.5*w)*(dx*dx+p.y*p.y+dz*dz);
            norm=std::max(norm,std::abs(p.x*p.x+p.y*p.y+p.z*p.z-1));
            j+=p.w*dz;
        }
        std::cout<<a<<" "<<(offset+external)/Z<<" "<<matter<<" "<<norm<<" "<<work<<" "<<j<<"\n";
    }
    return 0;
}
