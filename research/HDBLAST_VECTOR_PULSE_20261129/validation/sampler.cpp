// Adapter for testing the actual project kernel without changing the simulation.
#include "angular.hpp"
#include <cstdint>
#include <random>

extern "C" {
void evaluate(double s, double energy_product, int kind, unsigned n, const double *z,
              double *value, double *upper, double *integrated_upper, double *global_upper) {
    const bool like = kind == 2;
    const bool pole_only = kind == 0;
    vector_collision::Angular angular(s, energy_product);
    *integrated_upper = angular.local_envelope(like, pole_only);
    *global_upper = vector_collision::global_envelope(like, pole_only);
    for (unsigned i = 0; i < n; ++i) {
        value[i] = angular.kernel(z[i], like, pole_only);
        upper[i] = angular.angular_envelope(z[i], like, pole_only);
    }
}

void sample(double s, int kind, unsigned n, unsigned seed, unsigned *bins,
            double *max_ratio) {
    const bool like = kind == 2;
    const bool pole_only = kind == 0;
    vector_collision::Angular angular(s, s/4.);
    std::mt19937_64 rng(seed);
    auto uniform = [&]() { return (static_cast<double>(rng() >> 12) + .5) * 0x1p-52; };
    for (unsigned i = 0; i < n; ++i) {
        const double z = angular.sample_envelope(like, pole_only, uniform);
        const double ratio = angular.kernel(z, like, pole_only) /
                             angular.angular_envelope(z, like, pole_only);
        *max_ratio = std::max(*max_ratio, ratio);
        if (uniform() < ratio) {
            unsigned bin = (z > -.5) + (z > 0.) + (z > .5);
            ++bins[bin];
        }
    }
}
}
