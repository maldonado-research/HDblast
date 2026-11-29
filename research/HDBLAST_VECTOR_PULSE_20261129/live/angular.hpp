// Spin-averaged massive Dirac vector on a three-dimensional shell. Units m=c=1.
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace vector_collision {
constexpr double M = 8300.;
constexpr double mass2 = M*M;
constexpr double width = 0.035;
constexpr double pi = 3.14159265358979323846;
constexpr double g2 = 12.*pi*width;

struct Angular {
    double s, beta, inverse_s_mod2, real_s, factor, t_numerator_bound;
    double pole_integral, transfer_bound;

    // factor multiplies a squared-amplitude term to give d(v_Moller sigma)/dz.
    Angular(double energy_squared, double energy_product) : s(energy_squared) {
        beta = std::sqrt(1.-4./s);
        const double imaginary = width*(s+2.)*beta;
        inverse_s_mod2 = 1./((s-mass2)*(s-mass2)+imaginary*imaginary);
        real_s = (s-mass2)*inverse_s_mod2;
        factor = g2*g2*beta/(64.*pi*energy_product);
        t_numerator_bound = 4.*(s-2.)*(s-2.);
        pole_integral = factor*inverse_s_mod2*2.*(s*s+8.*s+(s-4.)*(s-4.)/3.);
        transfer_bound = factor*t_numerator_bound*2./(mass2*(mass2+s-4.));
    }

    // like includes the final identical-particle 1/2; its incoming-pair 1/2 is separate.
    double kernel(double z, bool like, bool pole_only=false) const {
        const double t=-.5*(s-4.)*(1.-z), u=-.5*(s-4.)*(1.+z);
        const double dt=1./(t-mass2), du=1./(u-mass2);
        const double pole=(s*s+8.*s+(s-4.)*(s-4.)*z*z)*inverse_s_mod2;
        if (pole_only) return like ? 0. : factor*pole;
        const double t_square=2.*((s-2.)*(s-2.)+(u-2.)*(u-2.)+4.*t)*dt*dt;
        if (like) {
            const double u_square=2.*((s-2.)*(s-2.)+(t-2.)*(t-2.)+4.*u)*du*du;
            return .5*factor*(t_square+u_square+4.*(s*s-8.*s+12.)*dt*du);
        }
        return factor*(pole+t_square+4.*(u*u-8.*u+12.)*real_s*dt);
    }

    double local_envelope(bool like, bool pole_only) const {
        if (pole_only) return like ? 0. : pole_integral;
        return like ? 2.*transfer_bound : 2.*(pole_integral+transfer_bound);
    }

    double angular_envelope(double z, bool like, bool pole_only) const {
        const double t=mass2+.5*(s-4.)*(1.-z), u=mass2+.5*(s-4.)*(1.+z);
        const double pole=kernel(z,false,true);
        if (pole_only) return like ? 0. : pole;
        if (like) return factor*t_numerator_bound*(1./(t*t)+1./(u*u));
        return 2.*(pole+factor*t_numerator_bound/(t*t));
    }

    template<class Draw> double sample_envelope(bool like, bool pole_only, Draw&& draw) const {
        if (pole_only || (!like && draw()*(pole_integral+transfer_bound)<pole_integral)) {
            const double A=s*s+8.*s, B=(s-4.)*(s-4.);
            double z;
            do { z=2.*draw()-1.; } while(draw()*(A+B)>A+B*z*z);
            return z;
        }
        // Invert the normalized shifted inverse-square density in y=(1-z)/2.
        const double u=draw();
        const double z=1.-2.*u/(1.+(1.-u)*(s-4.)/mass2);
        return like && draw()<.5 ? -z : z;
    }
};

inline double global_envelope(bool like, bool pole_only) {
    // v_Moller <= 2 beta. Split at s0 and bound the pole denominator on each side.
    constexpr double s0=.96*mass2;
    const double pole=std::max(24.*pi*width*width*(s0+2.)*(s0+2.)/(s0*(s0-mass2)*(s0-mass2)),
                               24.*pi/(s0*std::sqrt(1.-4./s0)));
    const double transfer=g2*g2/(2.*pi*mass2);
    if (pole_only) return like ? 0. : pole;
    return like ? 2.*transfer : 2.*(pole+transfer);
}
}  // namespace vector_collision
