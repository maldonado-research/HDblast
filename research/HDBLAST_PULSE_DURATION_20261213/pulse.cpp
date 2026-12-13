// Two-state evolution in the energy basis, one unitary step at a time.
#include <cmath>
#include <vector>
#include <algorithm>
struct State { double a=0., b=0., c=1., d=0.; }; // (a+ib,c+id)
inline void evolve(State &s, double z, double x) {
    // exp(-i (z sigma_z + x sigma_x)).
    double r = std::sqrt(z*z+x*x);
    double u=std::cos(r), v=r>0 ? std::sin(r)/r : 1.;
    auto [a,b,c,d]=s;
    s={u*a+v*(z*b+x*d),u*b-v*(z*a+x*c),u*c+v*(x*b-z*d),u*d-v*(x*a-z*c)};
}
extern "C" double sweep(int n, int steps, double T, const double *radii, const double *cosines,
                         double *yield) {
    const double m=.28611890789888017, dt=T/steps, pi=std::acos(-1.);
    const double offset=std::sqrt(3.)/6.;
    const double a=.25+offset, b=.25-offset;
    std::vector<double> first(steps),second(steps);
    auto impulse=[&](double q) {double s=std::sin(pi*q/steps);return .01*T*s*s*s*s;};
    for(int i=0;i<steps;i++) {
        double L=impulse(i+.5-offset), R=impulse(i+.5+offset);
        first[i]=dt*(a*L+b*R);
        second[i]=dt*(b*L+a*R);
    }
    double err=0.;
    #pragma omp parallel for reduction(max:err) num_threads(3)
    for (int j=0;j<n;j++) {
        const double r=radii[j], w=std::sqrt(m*m+r*r), p=r*cosines[j]/w;
        const double g=std::sqrt(1.-p*p), h=dt*w/2.;
        State s;
        for (int t=0;t<steps;t++) {
            double A=first[t], B=second[t];
            evolve(s,h+A*p,A*g);
            evolve(s,h+B*p,B*g);
        }
        yield[j]=s.a*s.a+s.b*s.b;
        err=std::max(err,std::abs(yield[j]+s.c*s.c+s.d*s.d-1.));
    }
    return err;
}
