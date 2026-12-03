// Proper-time polarization modes on each of the two identical emitting tubes.
// The wall-time integrator multiplies the proper-time derivatives by tube lapse.
#include <cmath>
#include <fstream>

struct Emitter {
    bool prescribed = false;
    bool shielded = false;
    bool energy_from_fluence = false;
    double omega = 0.;
    double coupling = 0.;
    double omega2 = 0.;
    double coupling2 = 0.;
    double initial_energy = 0.;

    double initial_q(double radius) const {
        return prescribed ? 0. : std::sqrt(2. * radius * initial_energy) / omega;
    }

    double incoming(double radius, double momentum, double momentum2) const {
        return -0.5 * (coupling * momentum + coupling2 * momentum2) / radius;
    }

    double kinetic(double radius, double momentum, double momentum2) const {
        return 0.5 * radius * (momentum * momentum + momentum2 * momentum2);
    }

    double potential(double radius, double q, double q2) const {
        return 0.5 * (omega * omega * q * q + omega2 * omega2 * q2 * q2) / radius;
    }
};
