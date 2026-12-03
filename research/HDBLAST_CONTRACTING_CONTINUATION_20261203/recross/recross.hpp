// Every branch starts from the same live collar state at the descending edge.
// Solver::rhs is the historical bulk, shell, boundary and neutral-field system.
struct Stepper {
    Solver &s;
    vector<double> dy, stage, weighted;
    explicit Stepper(Solver &solver, size_t n) : s(solver), dy(n), stage(n), weighted(n) {}
    double step(const vector<double> &left, double dt, vector<double> &next, int coordinate) {
        s.rhs(left, dy);
        for (size_t j = 0; j < left.size(); ++j) {
            weighted[j] = dy[j];
            stage[j] = left[j] + .5 * dt * dy[j];
        }
        s.rhs(stage, dy);
        for (size_t j = 0; j < left.size(); ++j) {
            weighted[j] += 2. * dy[j];
            stage[j] = left[j] + .5 * dt * dy[j];
        }
        s.rhs(stage, dy);
        for (size_t j = 0; j < left.size(); ++j) {
            weighted[j] += 2. * dy[j];
            stage[j] = left[j] + dt * dy[j];
        }
        s.rhs(stage, dy);
        for (size_t j = 0; j < left.size(); ++j)
            next[j] = left[j] + dt / 6. * (weighted[j] + dy[j]);
        if (local_position_active && !envelope_active)
            next[PHI] = support_begin + support_width * next[LOCAL_POSITION];
        return dt / 6. * (weighted[coordinate] + dy[coordinate]);
    }
    // Solve for a coordinate using its integrated increment, separate from the
    // large origin in wall time or scalar position. These crossings descend.
    double land(const vector<double> &left, double upper, vector<double> &next, int coordinate,
                double target) {
        const double offset = left[coordinate] - target;
        if (offset < 0. || offset + step(left, upper, next, coordinate) > 0.)
            throw std::runtime_error("Unbracketed descending coordinate");
        double low = 0., high = upper;
        for (int j = 0; j < 54; ++j) {
            const double mid = .5 * (low + high);
            if (offset + step(left, mid, next, coordinate) > 0.)
                low = mid;
            else
                high = mid;
        }
        const double dt = .5 * (low + high);
        step(left, dt, next, coordinate);
        if (std::abs(next[coordinate] - target) > 2.e-14)
            throw std::runtime_error("Event alignment failed");
        next[coordinate] = target;
        if (coordinate == LOCAL_POSITION)
            next[PHI] = support_begin + support_width * target;
        return dt;
    }
};

void recross_group(Solver &s, const vector<double> &left, double t0, double max_dt, double dt0,
                   bool high_resolution, std::map<std::string, double> &out) {
    Stepper stepper(s, left.size());
    vector<double> edge(left.size()), trial(left.size());
    const double te = t0 + stepper.land(left, 2.5 * max_dt, edge, PHI, support_begin + support_width);
    save_shell(out, "edge", shell_state(te, edge, wall(edge, edge[s.index(0, I)])));
    const double m = oscillator(edge).mass, action = edge[COMOVING_PARENT_ACTION];
    const double R = std::sqrt(2. * m * action / std::pow(edge[A_W], 3));
    const double pi = std::acos(-1.);
    for (int quarter = 0; quarter < 4; ++quarter) {
        if (high_resolution && quarter % 2)
            continue;
        const double theta = .5 * pi * quarter;
        for (int refinement = 0; refinement < 2; ++refinement) {
            const double phase_step = refinement ? .003125 : .00625;
            const std::string tag =
                "branch" + std::to_string(quarter) + "_" + std::to_string(refinement);
            vector<double> y = edge;
            y[LOCAL_POSITION] = 1.;
            y[CHI] = R * std::cos(theta) / m;
            y[CHI_VEL] = R * std::sin(theta);
            envelope_active = false;
            const auto record = [&](const std::string &name, double elapsed) {
                save_shell(out, tag + "_" + name,
                           shell_state(te + elapsed, y, wall(y, y[s.index(0, I)])));
            };
            const auto prefix = tag + "_diag_";
            const auto peak = [&](const std::string &key, double v) {
                double &value = out[prefix + key];
                value = std::max(value, std::abs(v));
            };
            double minf = 1.e100, minn = 1.e100, max_wkb = 0.;
            Diag last_geom;
            const auto check = [&](bool past_marker = false) {
                Diag &z = last_geom;
                z = Diag{};
                s.rhs(y, stepper.dy, &z);
                minf = std::min(minf, z.minf);
                minn = std::min(minn, z.minn);
                auto chi = oscillator(y);
                auto gas = charged_gas(y);
                const double r = z.r;
                const double U = source_sheet.kinetic(r, y[SOURCE_P], y[SOURCE_P2]) +
                                 source_sheet.potential(r, y[SOURCE_Q], y[SOURCE_Q2]);
                peak("source", 2. * (U - source_sheet.initial_energy) + y[EMITTED] - y[RETURNED] +
                                   y[SOURCE_FAR] + y[SOURCE_LOAD] - y[SOURCE_EXPANSION]);
                peak("friedmann", z.fried);
                peak("neutral", std::pow(y[A_W], 3) * chi.energy + y[CHI_PRESS_WORK] + y[DECAY_ENERGY] -
                                    y[CHI_DRIVE_WORK] - y[CHI_MASS_WORK]);
                const double driver = z.ew - y[RAD] - z.sh - chi.energy - gas.energy;
                peak("driver", std::pow(y[A_W], 3) * driver + y[PSI_PRESS_WORK] - y[PSI_EM_WORK] +
                                   y[CHI_DRIVE_WORK] + y[CHI_MASS_WORK]);
                peak("surface",
                     std::pow(y[A_W], 3) * z.ew + y[SHELL_WORK] - y[SHELL_IN] + y[SHELL_OUT]);
                peak("sheet", std::pow(y[A_W], 4) * z.sh - y[WAVE_TO_SHEET] - y[SCALAR_TO_SHEET] +
                                  y[ELECTRIC_WORK_A4]);
                peak("tube_radius", r - y[VOLUME]);
                if (envelope_active)
                    max_wkb = std::max(max_wkb, std::abs(y[H]) / chi.mass);
                const int code =
                    !std::isfinite(z.fried) || z.minn <= 0. || z.minr <= 0. ? 2
                    : z.minf <= 0.                                          ? 1
                    : z.minmass <= 0. || z.maxrx >= 0.                      ? 3
                    : std::abs(z.fried) > 1.e-7 || out[prefix + "source"] > 1.e-7 ||
                            out[prefix + "neutral"] > 1.e-7 || out[prefix + "driver"] > 1.e-7 ||
                            out[prefix + "surface"] > 1.e-7 || out[prefix + "sheet"] > 1.e-7
                        ? 4
                    : max_wkb >= .01 ? 5
                                     : 0;
                if (!past_marker && (code || y[DAUGHTER_REST] != 0. || chi.width != 0. ||
                                     !std::isfinite(y[PI]) || y[PI] >= 0.))
                    throw std::runtime_error(
                        "Left the regular descending pre-decay sector during recross");
                if (!std::isfinite(y[PI]) || y[DAUGHTER_REST] < 0.)
                    throw std::runtime_error("Invalid branch state");
                return code;
            };
            record("entry", 0.);
            check();
            // Use duration relative to this edge. Subtracting global times loses
            // significant digits across a ~10^-13-wide microscopic traversal.
            double elapsed = 0.;
            int microsteps = 0;
            while (y[LOCAL_POSITION] > 0.) {
                double dt = phase_step / m;
                const double shift = stepper.step(y, dt, trial, LOCAL_POSITION);
                if (y[LOCAL_POSITION] + shift <= 0.)
                    dt = stepper.land(y, dt, trial, LOCAL_POSITION, 0.);
                y.swap(trial);
                elapsed += dt;
                check();
                if (++microsteps > 10000)
                    throw std::runtime_error("Support exit not reached");
            }
            record("exit", elapsed);
            out[prefix + "layer_duration"] = elapsed;
            out[prefix + "layer_steps"] = microsteps;
            // Outside the compact support the field now oscillates freely. Match
            // to zero averaged pressure at its first zero-pressure crossing.
            double pressure = oscillator(y).pressure;
            for (int j = 0; pressure != 0.; ++j) {
                if (j > 3000)
                    throw std::runtime_error("No free pressure crossing");
                double dt = phase_step / m;
                stepper.step(y, dt, trial, LOCAL_POSITION);
                const double nextp = oscillator(trial).pressure;
                const bool crosses = std::signbit(pressure) != std::signbit(nextp) || nextp == 0.;
                if (crosses) {
                    double lo = 0., hi = dt;
                    for (int k = 0; k < 48; ++k) {
                        const double mid = .5 * (lo + hi);
                        stepper.step(y, mid, trial, LOCAL_POSITION);
                        if (std::signbit(oscillator(trial).pressure) == std::signbit(pressure))
                            lo = mid;
                        else
                            hi = mid;
                    }
                    dt = .5 * (lo + hi);
                    stepper.step(y, dt, trial, LOCAL_POSITION);
                }
                y.swap(trial);
                elapsed += dt;
                check();
                if (crosses)
                    break;
                pressure = nextp;
            }
            record("resolved_match", elapsed);
            const auto chi = oscillator(y);
            y[COMOVING_PARENT_ACTION] = std::pow(y[A_W], 3) * chi.energy / chi.mass;
            y[CHI] = 0.;
            y[CHI_VEL] = 0.;
            envelope_active = true;
            record("averaged_match", elapsed);
            check();
            out[prefix + "match_duration"] = elapsed;
            double macro_elapsed = 0.;
            int count = 0;
            while (y[PHI] > .012) {
                double dt = std::min(dt0, .05 / (source_sheet.omega2 * stepper.dy[SU]));
                const double shift = stepper.step(y, dt, trial, PHI);
                if (y[PHI] - .012 + shift <= 0.)
                    dt = stepper.land(y, dt, trial, PHI, .012);
                y.swap(trial);
                macro_elapsed += dt;
                check();
                if (y[A_W] < 1. || macro_elapsed > 2. || ++count > 3000000)
                    throw std::runtime_error("Downstream interpretation or integration limit reached");
            }
            record("downstream", elapsed + macro_elapsed);
            out[prefix + "postmatch_duration"] = macro_elapsed;
            out[prefix + "macro_steps"] = count;
            const double marker_elapsed = elapsed + macro_elapsed;
            save_geo(out, tag + "_marker_geom", last_geom);
            double horizon_elapsed = 0., min_a = y[A_W], min_phi = y[PHI], max_phi = y[PHI];
            int terminal_code = 0, extra_steps = 0, bounces = 0, scalar_minima = 0, scalar_maxima = 0,
                wall_maxima = 0;
            while (!terminal_code) {
                const Diag geo_left = last_geom;
                const double dt =
                    std::min({dt0, .05 / (source_sheet.omega2 * stepper.dy[SU]), 1. - horizon_elapsed});
                const double time_left = te + marker_elapsed + horizon_elapsed;
                stepper.step(y, dt, trial, PHI);
                y.swap(trial); // trial retains the valid left state
                horizon_elapsed = std::min(1., horizon_elapsed + dt);
                ++extra_steps;
                terminal_code = check(true);
                if (!terminal_code && y[PHI] >= support_begin)
                    terminal_code = 6;
                if (!terminal_code && y[A_W] <= 1.)
                    terminal_code = 7;
                if (!terminal_code && horizon_elapsed >= 1.)
                    terminal_code = 8;
                if (!terminal_code && y[DAUGHTER_REST] > 0.)
                    terminal_code = 9;
                const double elapsed_right = marker_elapsed + horizon_elapsed;
                const auto bracket = [&](const std::string &event) {
                    save_shell(out, tag + "_" + event + "_left",
                               shell_state(time_left, trial, wall(trial, trial[s.index(0, I)])));
                    record(event + "_right", elapsed_right);
                };
                if (trial[H] < 0. && y[H] >= 0. && ++bounces == 1)
                    bracket("first_bounce");
                if (trial[H] > 0. && y[H] <= 0. && ++wall_maxima == 1)
                    bracket("first_radius_maximum");
                if (trial[PI] < 0. && y[PI] >= 0. && ++scalar_minima == 1)
                    bracket("first_scalar_minimum");
                if (trial[PI] > 0. && y[PI] <= 0. && ++scalar_maxima == 1)
                    bracket("first_scalar_maximum");
                min_a = std::min(min_a, y[A_W]);
                min_phi = std::min(min_phi, y[PHI]);
                max_phi = std::max(max_phi, y[PHI]);
                if (terminal_code) {
                    bracket("terminal");
                    save_geo(out, tag + "_terminal_geom_left", geo_left);
                    save_geo(out, tag + "_terminal_geom_right", last_geom);
                }
                if (extra_steps > 3000000)
                    throw std::runtime_error("Exceeded post-marker step budget");
            }
            out[prefix + "terminal_code"] = terminal_code;
            out[prefix + "postmarker_time"] = horizon_elapsed;
            out[prefix + "postmarker_steps"] = extra_steps;
            out[prefix + "postmarker_bounces"] = bounces;
            out[prefix + "postmarker_scalar_minima"] = scalar_minima;
            out[prefix + "postmarker_scalar_maxima"] = scalar_maxima;
            out[prefix + "postmarker_radius_maxima"] = wall_maxima;
            out[prefix + "postmarker_minimum_a"] = min_a;
            out[prefix + "postmarker_minimum_phi"] = min_phi;
            out[prefix + "postmarker_maximum_phi"] = max_phi;
            out[prefix + "min_f"] = minf;
            out[prefix + "min_lapse"] = minn;
            out[prefix + "max_H_over_m"] = max_wkb;
        }
    }
}
