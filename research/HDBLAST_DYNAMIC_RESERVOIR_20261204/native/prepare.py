"""Generate the full two-field solver from the previous archived C++ launch calculation."""

from pathlib import Path
import runpy

PARENT = "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204"


def prepare(research, output):
    runpy.run_path(str(research/PARENT/"native/prepare.py"))["prepare"](output)
    s = output.read_text()

    def change(old,new):
        nonlocal s
        if s.count(old)!=1:
            raise ValueError(f"Ambiguous or absent inherited source anchor: {old}")
        s=s.replace(old,new)

    change("TRIGGER_COMOV_HEAT,\n    COUNT", """TRIGGER_COMOV_HEAT, CHARGE_WORK, CHARGE_AXIAL_PHI_WORK,
    CHARGE_FILL_WORK, CHARGE_PHI_GAUGE_WORK, CHARGE_Q_POTENTIAL_WORK, COUNT""")
    change("double trigger_b() { return trigger_mode == 1 ? .0002 : .0003; }",
           "double trigger_b() { return .0003; }")
    change("double trigger_lambda() { return trigger_mode == 2 ? 2.e5 : 0.; }",
           "double coupling_factor=1.;\ndouble trigger_lambda() { return trigger_mode ? 2.e5*coupling_factor : 0.; }")
    change("Values wall(const", """// Positive factorization of U(q)/V valid on either side of the true minimum.
double potential_ratio(double q) {
    const double x=q/trigger_F();
    return (1.-x)*(1.-x)*(1.+2.*x+3.*x*x/(1.-2.*trigger_b()));
}
struct Ramp { double s, ds; };
Ramp charge_ramp(double phi) {
    const auto rise=step((phi-.004)/.008), prep=step((phi-prepare_phi)/prepare_width);
    const auto fall=step((phi-fall_phi)/fall_width);
    const double c=prepare_height/height;
    return {rise[0]-c*prep[0]-(1.-c)*fall[0],
            rise[1]/.008-c*prep[1]/prepare_width-(1.-c)*fall[1]/fall_width};
}
Values wall(const""")
    lo=s.index("    const double gain=trigger_mode")
    hi=s.index("    const double gamma=0.;",lo)
    change(s[lo:hi],"""    const Ramp charging=charge_ramp(psi);
    const double u=potential_ratio(y[TRIGGER_Q]);
    double v=height*charging.s*u, dv=height*charging.ds*u;
""")
    lo=s.index("        const double vq=y[TRIGGER_V], qb=trigger_qb();")
    hi=s.index("        dy[TRIGGER_HEAT]=heat;",lo)
    change(s[lo:hi],"""        const double scalar=y[TRIGGER_Q], vq=y[TRIGGER_V];
        const Ramp charging=charge_ramp(y[PHI]);
        // Mode 1 couples throughout; mode 2 switches with the native V(phi)/V.
        const double gate=trigger_mode==2 ? charging.s : 1.;
        const double gate_phi=trigger_mode==2 ? charging.ds : 0.;
        const double q_axial=2.*trigger_lambda()*gate;
        const double phi_axial=2.*trigger_lambda()*scalar*gate_phi;
        const double force=q_axial*w.b*w.x, phi_force=phi_axial*w.b*w.x;
        const double axial_power=force*vq+phi_force*pi;
        const double heat=4.*vq*vq;
        dy[TRIGGER_Q]=vq;
        dy[TRIGGER_V]=force-charging.s*trigger_slope(scalar)-(3.*h+4.)*vq;
        dy[MOM]-=w.b*(q_axial*vq+phi_axial*pi);
        dy[TRIGGER_WORK]=force*vq;
        dy[CHARGE_WORK]=charging.ds*pi*trigger_excess(scalar);
        dy[CHARGE_FILL_WORK]=charging.ds*pi*height*potential_ratio(scalar);
        dy[CHARGE_Q_POTENTIAL_WORK]=charging.s*trigger_slope(scalar)*vq;
        dy[CHARGE_AXIAL_PHI_WORK]=phi_force*pi;
        dy[CHARGE_PHI_GAUGE_WORK]=.5*w.dk*(w.x*w.x-w.b*w.b)*pi;
""")
    change("argc != 45", "argc != 46")
    change("trigger_mode=std::stoi(argv[44]);", """trigger_mode=std::stoi(argv[44]);
    coupling_factor=std::stod(argv[45]);
    if(!std::isfinite(coupling_factor)) throw std::runtime_error("Nonfinite coupling scale");""")
    change("dy[PI] = .5 * w.dk", "dy[PI] = phi_force + .5 * w.dk")
    change("w.x*w.x-w.b*w.b)+force*vq);","w.x*w.x-w.b*w.b)+axial_power);")
    change("std::pow(a,4)*force*vq;", "std::pow(a,4)*axial_power;")
    change("potential+=trigger_excess(state[TRIGGER_Q]);","potential*=potential_ratio(state[TRIGGER_Q]);")
    lo=s.index("        const double excess=trigger_excess(y[TRIGGER_Q]);")
    hi=s.index("        const std::array<double,3> old_work",lo)
    change(s[lo:hi],"""        const Ramp charging=charge_ramp(y[PHI]);
        out["min_combined_potential"]=std::min(out["min_combined_potential"],
            height*charging.s*potential_ratio(y[TRIGGER_Q]));
        peak("trigger_balance_error",.5*y[TRIGGER_V]*y[TRIGGER_V]+charging.s*trigger_excess(y[TRIGGER_Q])+
            y[TRIGGER_HEAT]+y[TRIGGER_EXPANSION]-y[TRIGGER_WORK]-y[CHARGE_WORK]);
        peak("potential_balance_error",height*charging.s*potential_ratio(y[TRIGGER_Q])
             -y[CHARGE_FILL_WORK]-y[CHARGE_Q_POTENTIAL_WORK]);
""")
    change("y[SHELL_IN],y[SHELL_OUT],y[RAD],trigger_excess(y[TRIGGER_Q])};","""y[SHELL_IN],y[SHELL_OUT],y[RAD],trigger_excess(y[TRIGGER_Q]),charge_ramp(y[PHI]).s,
             height*charge_ramp(y[PHI]).s*potential_ratio(y[TRIGGER_Q]),y[CHARGE_WORK],
             y[CHARGE_FILL_WORK],y[CHARGE_AXIAL_PHI_WORK],y[CHARGE_PHI_GAUGE_WORK],y[CHARGE_Q_POTENTIAL_WORK]};""")
    # Native traces are dense at launch. Always record brackets of the registered events.
    change("double last_source_trace = -1.;","double last_source_trace = -1.;\n    bool force_trace=false;")
    change("if (trace_due) write_source_trace(t,z);","if (trace_due || force_trace) write_source_trace(t,z);\n        force_trace=false;")
    change("        const double max_omega = ", """        // Bounds for the local reciprocal axial frequency and scalar curvature.
        const auto charge=charge_ramp(y[PHI]);
        const double q=y[TRIGGER_Q], xx=q/trigger_F(), b=trigger_b();
        const double gq=trigger_mode==2 ? charge.s : 1.;
        const double gp=trigger_mode==2 ? q*charge.ds : 0.;
        const double axial_frequency=2.*std::abs(trigger_lambda()*previous_wall.b)*
            std::hypot(gq,gp)/std::sqrt(previous_wall.k);
        const double mass2=charge.s*trigger_scale()/(trigger_F()*trigger_F())*
            (3.*xx*xx-2.*(1.+b)*xx+b);
        const double new_frequency=std::max(axial_frequency,std::sqrt(std::abs(mass2)));
        if(new_frequency>0.) dt=std::min(dt,.05/new_frequency);
        const double max_omega = """)
    change("        steps++;","""        steps++;
        if(q<trigger_qb() && y[TRIGGER_Q]>=trigger_qb()) out["saddle_crossings_up"]+=1.;
        if(q>=trigger_qb() && y[TRIGGER_Q]<trigger_qb()) out["saddle_crossings_down"]+=1.;
        for(const auto &level : std::array<std::pair<const char*,double>,2>{{{"saddle",trigger_qb()},{"well",trigger_F()}}}) {
            if(q<level.second && y[TRIGGER_Q]>=level.second && !out.count(std::string(level.first)+"_time")) {
                const double frac=(level.second-q)/(y[TRIGGER_Q]-q);
                const auto key=std::string(level.first);
                out[key+"_left"]=t; out[key+"_right"]=t+dt; out[key+"_time"]=t+dt*frac;
                const auto lerp=[frac](double x,double y){return x+frac*(y-x);};
                const double phi=lerp(oldphi,y[PHI]), level_s=charge_ramp(phi).s;
                out[key+"_phi"]=phi; out[key+"_S"]=level_s;
                out[key+"_W"]=height*level_s*potential_ratio(level.second);
                out[key+"_radius"]=lerp(olda,y[A_W]); out[key+"_H"]=lerp(oldh,y[H]);
                out[key+"_qdot_left"]=old_scalar_v; out[key+"_qdot_right"]=y[TRIGGER_V];
                out[key+"_qdot"]=lerp(old_scalar_v,y[TRIGGER_V]);
                out[key+"_qwork"]=lerp(old_q_work,y[TRIGGER_WORK]);
                out[key+"_fillwork"]=lerp(old_fill,y[CHARGE_FILL_WORK]);
                out[key+"_heat"]=lerp(old_heat,y[TRIGGER_HEAT]);
                out[key+"_potential_below_saddle"]=level_s*trigger_excess(level.second);
                out[key+"_phi_axial_work"]=lerp(old_phi_axial,y[CHARGE_AXIAL_PHI_WORK]);
                out[key+"_potential_q_work"]=lerp(old_q_pot,y[CHARGE_Q_POTENTIAL_WORK]);
                out[key+"_rho"]=lerp(previous_wall.e,wall(y,y[s.index(0,I)]).e);
                out[key+"_radiation"]=lerp(old_rad,y[RAD]);
                force_trace=true;
            }
        }""")
    change("        const double old_wall_mass=", """        const double old_scalar_v=y[TRIGGER_V], old_q_work=y[TRIGGER_WORK];
        const double old_phi_axial=y[CHARGE_AXIAL_PHI_WORK], old_q_pot=y[CHARGE_Q_POTENTIAL_WORK];
        const double old_fill=y[CHARGE_FILL_WORK], old_heat=y[TRIGGER_HEAT], old_rad=y[RAD];
        const double old_wall_mass=""")
    # Keep the 5D integration and guards live, writing a compact trace at late times.
    lo=s.index("const bool trace_due =")
    hi=s.index(";",lo)+1
    change(s[lo:hi],"""const bool trace_due = t<.02 ? (y[SU]-last_source_trace>=.000005) :
            y[SU]-last_source_trace >= (t<.1 ? .00002 : .0005);""")
    change("        const Mark left=mark(t,previous_wall);", """        const double ratio=previous_wall.e>0. ? y[RAD]/previous_wall.e : 0.;
        if(ratio>out["peak_radiation_fraction"]) {
            out["peak_radiation_fraction"]=ratio; out["peak_radiation_time"]=t;
            out["peak_radiation_radius"]=y[A_W]; out["peak_radiation_H"]=y[H];
        }
        out["max_actual_potential"]=std::max(out["max_actual_potential"],height*charging.s*potential_ratio(y[TRIGGER_Q]));
        out["max_ramp"]=std::max(out["max_ramp"],charging.s);
        out["min_q_over_F"]=std::min(out["min_q_over_F"],y[TRIGGER_Q]/trigger_F());
        if(y[TRIGGER_Q]/trigger_F()>out["max_q_over_F"]) {
            out["max_q_over_F"]=y[TRIGGER_Q]/trigger_F(); out["max_q_time"]=t;
        }
        if(charging.s>0.) out["last_active_time"]=t;
        const Mark left=mark(t,previous_wall);""")
    # The old scalar acceleration also appears in inherited output-only event records.
    header=(research/"HDBLAST_CONTRACTING_CONTINUATION_20261203/live/events.hpp").read_text()
    anchor=".5 * w.dk * (w.x * w.x - w.b * w.b) - w.dv"
    if header.count(anchor)!=1:
        raise ValueError("Unknown native event diagnostic format")
    correction="(trigger_mode==2 ? 2.*trigger_lambda()*y[TRIGGER_Q]*charge_ramp(y[PHI]).ds*w.b*w.x : 0.)"
    change('#include "events.hpp"',header.replace(anchor,correction+" + "+anchor))
    output.write_text(s)
