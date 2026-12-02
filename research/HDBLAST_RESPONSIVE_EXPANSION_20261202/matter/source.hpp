#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace neutral {
struct State { double phi, pi, Y; };
struct Rates {
    double R, c, d, target, gamma_eff, dphi, dpi, dY, energy, pressure, accept;
};

inline std::array<double, 5> edges(double c, double d, double cap) {
    std::array<double, 5> x{-1., 1., std::clamp((c-cap)/d,-1.,1.),
                             std::clamp(c/d,-1.,1.), std::clamp((c+cap)/d,-1.,1.)};
    std::sort(x.begin(),x.end());
    return x;
}

// Exact positive-piece trapezoids for the inherited hard angular availability law.
inline std::array<double,2> endpoints(double u,double v,double c,double d,double cap) {
    if(std::abs(c-d*((u+v)*.5)) >= cap) return {1.,1.};
    return {std::min(1.,std::abs(c-d*u)/cap), std::min(1.,std::abs(c-d*v)/cap)};
}

inline double acceptance(double c,double d,double cap) {
    if(cap<=0. || std::abs(c)>=std::abs(d)+cap) return 1.;
    if(std::abs(d)>=std::abs(c)+cap) return 1.-cap/(2.*std::abs(d));
    if(d==0.) return std::min(1.,std::abs(c)/cap);
    const auto x=edges(c,d,cap);
    double sum=0.;
    for(size_t i=1;i<x.size();++i) {
        const auto f=endpoints(x[i-1],x[i],c,d,cap);
        sum+=(x[i]-x[i-1])*(f[0]+f[1])/4.;
    }
    return sum;
}

inline double direction(double c,double d,double cap,double probability) {
    if(!(probability>=0. && probability<=1.)) throw std::domain_error("Invalid birth quantile");
    if(cap<=0. || d==0. || std::abs(c)>=std::abs(d)+cap) return 2.*probability-1.;
    const auto x=edges(c,d,cap);
    double remaining=2.*probability*acceptance(c,d,cap);
    for(size_t i=1;i<x.size();++i) {
        const double width=x[i]-x[i-1];
        if(width==0.) continue;
        const auto f=endpoints(x[i-1],x[i],c,d,cap);
        const double area=.5*width*(f[0]+f[1]);
        if(remaining<=area && area>0.) {
            if(remaining<=0.) return x[i-1];
            const double q=remaining/width;
            const double discr=std::max(0.,f[0]*f[0]+2.*(f[1]-f[0])*q);
            return x[i-1]+width*std::clamp(2.*q/(f[0]+std::sqrt(discr)),0.,1.);
        }
        remaining-=area;
    }
    return 1.;
}

inline Rates evaluate(const State& s,double a,double H,double Ez,double action_over_m4,double charge_to_mass) {
    if(!(s.phi>=.5295 && s.Y>=0. && a>0.))
        throw std::domain_error("Neutral source left its constant-coupling postbirth domain");
    const double x=(s.phi-.53)/.003+.5;
    double opening=1., slope=0.;
    if(x<1.) {
        const double z=1./(1.-x)-1./x, small=std::exp(-std::abs(z));
        opening=(z>=0.?1.:small)/(1.+small);
        slope=small/((1.+small)*(1.+small))*(1./(x*x)+1./((1.-x)*(1.-x)));
    }
    const double R=.95+.1*opening;
    const double dR=.1/.003*slope;
    const double a3=a*a*a;
    const double beta2=std::max(0.,1.-1./(R*R));
    const double bare_width=40.*R*beta2*std::sqrt(beta2);
    const double p2=std::max(0.,(R-1.)*(R+1.));
    const double p=std::sqrt(p2);
    const double d=charge_to_mass*Ez;
    const double c=p>0.? H*p+R*dR*s.pi/p : 0.;
    const double pi_const=std::acos(-1.);
    const double cap=p>0.? (pi_const*pi_const/6.)*action_over_m4*bare_width*s.Y/(a3*p2) : 0.;
    const double accept=acceptance(c,d,cap);
    const double rate=bare_width*accept;
    const double stiff=.5*s.pi*s.pi;
    return {R,c,d,cap,rate,s.pi,-3.*H*s.pi-dR*s.Y/a3,-rate*s.Y,
            stiff+R*s.Y/a3,stiff,accept};
}
}  // namespace neutral
