// Accepted shell states, including the phase-resolved neutral degree of freedom.
// Angular volume of the round three-sphere is factored out, as in the parent.
constexpr const char *mark_names[] = {"t",          "a",
                                      "H",          "phi",
                                      "pi",         "rho",
                                      "pressure",   "mu",
                                      "K",          "X",
                                      "B",          "acc",
                                      "ddphi",      "mu_dot",
                                      "action",     "mass",
                                      "mass_ratio", "mass_rate",
                                      "width",      "chi",
                                      "chi_vel",    "minimum",
                                      "chi_energy", "chi_pressure",
                                      "active",     "local_position",
                                      "D",          "C",
                                      "R",          "far",
                                      "expansion",  "q1",
                                      "p1",         "q2",
                                      "p2",         "dk",
                                      "dV",         "gamma",
                                      "chi_force",  "sheet",
                                      "R4",         "K4"};
using ShellState = std::array<double, sizeof(mark_names) / sizeof(*mark_names)>;

ShellState shell_state(double time, const vector<double> &y, const Values &w) {
    const double a = y[A_W], h = y[H], pi = y[PI];
    const double spatial = h * h + 1. / (a * a);
    const auto chi = oscillator(y);
    return {time,
            a,
            h,
            y[PHI],
            pi,
            w.e,
            w.p,
            y[MASS],
            w.k,
            w.x,
            w.b,
            w.acc,
            .5 * w.dk * (w.x * w.x - w.b * w.b) - w.dv - (3 * h + w.gamma) * pi - chi.drive_slope -
                chi.mass_gradient,
            -4. * std::pow(a, 4) * (w.pressure * h + w.flux * (1. + w.e)),
            std::pow(a, 3) * chi.energy / chi.mass,
            chi.mass,
            chi.mass_ratio,
            chi.mass_slope * pi,
            chi.width,
            y[CHI],
            y[CHI_VEL],
            chi.minimum,
            chi.energy,
            chi.pressure,
            envelope_active ? 1. : 0.,
            y[LOCAL_POSITION],
            y[DAUGHTER_REST],
            y[EMITTED],
            y[RETURNED],
            y[SOURCE_FAR],
            y[SOURCE_EXPANSION],
            y[SOURCE_Q],
            y[SOURCE_P],
            y[SOURCE_Q2],
            y[SOURCE_P2],
            w.dk,
            w.dv,
            w.gamma,
            -chi.drive_slope - chi.mass_gradient,
            w.sheet,
            6. * (w.acc + spatial),
            12. * (w.acc * w.acc + spatial * spatial)};
}
void save_shell(std::map<std::string, double> &out, const std::string &tag, const ShellState &mark) {
    for (size_t i = 0; i < mark.size(); ++i)
        out[tag + "_" + mark_names[i]] = mark[i];
}
void save_bracket(std::map<std::string, double> &out, const std::string &event, const ShellState &left,
                  const ShellState &right) {
    const std::string tag = "evt_" + event;
    if (out.count(tag + "_left_t"))
        return;
    save_shell(out, tag + "_left", left);
    save_shell(out, tag + "_right", right);
}
void save_geo(std::map<std::string, double> &out, const std::string &tag, const Diag &z) {
    out[tag + "_f_min"] = z.minf;
    out[tag + "_r"] = z.f_node_r;
    out[tag + "_u"] = z.f_node_u;
    out[tag + "_rx"] = z.f_node_rx;
    out[tag + "_lapse_min"] = z.minn;
    out[tag + "_r_min"] = z.minr;
    out[tag + "_bulk_mass_min"] = z.minmass;
    out[tag + "_mu_tube"] = z.mass;
}
