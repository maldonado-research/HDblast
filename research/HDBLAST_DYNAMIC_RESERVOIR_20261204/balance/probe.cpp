// Evaluate the generated native solver's unmodified RHS once at chosen states.
// The renamed standalone entry point is never called. C++ implicitly returns
// zero from the original main; its body is outside the scope of this probe.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main launch_full_collar
#include "solver.cpp"
#undef main
#pragma GCC diagnostic pop

int main() {
    // The two late pieces of the inherited old-field potential and gauge.
    prepare_phi = .36;
    prepare_width = .01;
    prepare_height = .05;
    prepare_gauge = 3400.;
    fall_phi = .5265;
    fall_width = .003;
    late_gauge = 2.5;
    // Other matter is absent in this local constitutive test.
    amplitude = 0.;
    Solver solver(1, .002, .123, .4998200679213546, 3.978390411532412);
    double phi, x, pi, v, electric, magnetic;
    std::cout << std::setprecision(17);
    while (std::cin >> phi >> x >> pi >> v >> electric >> magnetic) {
        vector<double> state(COUNT + 3 * P), rate(state.size());
        const double a = 2.1, h = .12, incident = -.0027;
        state[A_W] = a;
        state[H] = h;
        state[MASS] = 4.;
        state[PHI] = phi;
        state[PI] = pi;
        state[TRIGGER_Q] = x * trigger_F();
        state[TRIGGER_V] = v;
        state[RAD] = .001;
        state[C] = magnetic * a / 2.;
        state[solver.index(0, I)] = incident;
        state[MOM] = electric * wall(state, incident).k;
        const auto w = wall(state, incident);
        std::cout << w.k << ' ' << w.e << ' ' << w.p << ' ' << w.dv;
        for (auto mode : {0, 2}) {
            trigger_mode = mode;
            solver.rhs(state, rate);
            for (auto index : {PI, TRIGGER_V, MOM, C, RAD, CHARGE_FILL_WORK}) {
                std::cout << ' ' << rate[index];
            }
        }
        std::cout << '\n';
    }
}
