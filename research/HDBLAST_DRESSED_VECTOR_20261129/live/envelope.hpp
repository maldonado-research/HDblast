// Common exact thinning law for the Born and two dressed opposite-charge amplitudes.
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "angular.hpp"
#include "dressed.hpp"

#ifndef HDBLAST_PAIRED_TABLE_BOUND
#define HDBLAST_PAIRED_TABLE_BOUND 0.0
#endif

namespace dressed_collision {
enum Model { born=0, phase=1, additive_k=2 };

struct Law {
    const hd29_dressed::Table& table;
    const Model model;
    const double coefficient_bound, epsilon, unlike_limit;

    Law(const hd29_dressed::Table& t, int m):
        table(t), model(static_cast<Model>(m)),
        coefficient_bound(std::max({double(HDBLAST_PAIRED_TABLE_BOUND),t.global_coefficient_bound(0),t.global_coefficient_bound(1)})),
        epsilon(std::sqrt(global_delta(coefficient_bound)/vector_collision::global_envelope(false,false))),
        unlike_limit((1.+epsilon)*vector_collision::global_envelope(false,false)+(1.+1./epsilon)*global_delta(coefficient_bound)) {
        if (HDBLAST_PAIRED_TABLE_BOUND>0. && coefficient_bound!=HDBLAST_PAIRED_TABLE_BOUND)
            throw std::runtime_error("Refined table exceeds the common coefficient ceiling");
        if (!(epsilon>0.) || m<0 || m>2) throw std::runtime_error("Invalid dressed model/envelope");
    }

    static double global_delta(double b) {
        using namespace vector_collision;
        // Uses |d^1| <= 1, convex interpolation of C=48 pi Delta a/(g^2 beta x),
        // and s <= 4 E1 E2. Factor 1/4 is the unpolarized spin average.
        return g2*g2*b*b/(32.*pi*mass2);
    }

    double uniform_part(const vector_collision::Angular& a) const {
        return (1.+1./epsilon)*a.factor*(a.s/vector_collision::mass2)*coefficient_bound*coefficient_bound/4.;
    }

    double local_envelope(const vector_collision::Angular& a,bool like) const {
        if(like) return a.local_envelope(true,false);
        return (1.+epsilon)*a.local_envelope(false,false)+2.*uniform_part(a);
    }

    double angular_envelope(const vector_collision::Angular& a,double z,bool like) const {
        if(like) return a.angular_envelope(z,true,false);
        return (1.+epsilon)*a.angular_envelope(z,false,false)+uniform_part(a);
    }

    template<class Draw>
    double sample_envelope(const vector_collision::Angular& a,bool like,Draw&& random) const {
        if(like) return a.sample_envelope(true,false,random);
        const double base=(1.+epsilon)*a.local_envelope(false,false);
        if(random()*(base+2.*uniform_part(a))<base) return a.sample_envelope(false,false,random);
        return 2.*random()-1.;
    }

    double kernel(const vector_collision::Angular& a,double z,bool like) const {
        if(like || model==born) return a.kernel(z,like,false);
        return a.factor*table.at(a.s,model==phase?0:1).kernel(z);
    }
};
}  // namespace dressed_collision
