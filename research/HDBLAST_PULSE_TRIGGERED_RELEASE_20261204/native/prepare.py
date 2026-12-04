"""Add one canonical release field to the archived #216 solver for the local first-crossing test."""

import gzip
import hashlib
from pathlib import Path

PARENT_SHA256 = "3724b9c06ab401232b7280e8ca7a9709bd138347c010d901597480c8e68d03a3"


def prepare(output):
    raw = gzip.decompress(Path(__file__).with_name("parent.cpp.gz").read_bytes())
    if hashlib.sha256(raw).hexdigest() != PARENT_SHA256:
        raise ValueError("Unexpected generated parent.cpp SHA256")
    source = raw.decode()

    def change(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError(f"Parent insertion anchor is ambiguous or absent: {old}")
        source = source.replace(old, new)

    change("    COUNT\n};", """    TRIGGER_Q, TRIGGER_V, TRIGGER_WORK, TRIGGER_HEAT, TRIGGER_EXPANSION, TRIGGER_COMOV_HEAT,
    COUNT
};""")
    change("Values wall(const", """// Additional field is initialized at zero and studied only up to its first saddle.
int trigger_mode = 0;
double trigger_b() { return trigger_mode == 1 ? .0002 : .0003; }
double trigger_scale() { return 12.*height/(1.-2.*trigger_b()); }
double trigger_F() { return std::sqrt(trigger_scale()*trigger_b())/4.; }
double trigger_qb() { return trigger_F()*trigger_b(); }
double trigger_lambda() { return trigger_mode == 2 ? 2.e5 : 0.; }
double trigger_excess(double q) {
    const double x=q/trigger_F(), b=trigger_b();
    // U(q)-V, evaluated without loss of precision at its very small barrier.
    return trigger_scale()*x*x*(.25*x*x-(1.+b)*x/3.+.5*b);
}
double trigger_slope(double q) {
    const double x=q/trigger_F();
    return trigger_scale()/trigger_F()*x*(x-trigger_b())*(x-1.);
}
Values wall(const""")
    change("    double v=height*rise", """    const double gain=trigger_mode == 1 ? std::exp(std::tanh(y[TRIGGER_Q]/trigger_qb())) : 1.;
    k*=gain;
    dk*=gain;
    release_dk*=gain;
    double v=trigger_excess(y[TRIGGER_Q])+height*rise""")
    change("    const auto chi=oscillator(y);\n    const auto gas=charged_gas(y);\n    e+=", """    const double kinetic=.5*y[TRIGGER_V]*y[TRIGGER_V];
    e+=kinetic;
    p+=kinetic;
    const auto chi=oscillator(y);
    const auto gas=charged_gas(y);
    e+=""")
    change("        dy[PHI] = pi;", """        const double vq=y[TRIGGER_V], qb=trigger_qb();
        const double u=std::tanh(y[TRIGGER_Q]/qb);
        const double dk_dq=trigger_mode == 1 ? w.k*(1.-u*u)/qb : 0.;
        const double force=.5*dk_dq*(w.x*w.x-w.b*w.b)+2.*trigger_lambda()*w.b*w.x;
        const double heat=4.*vq*vq;
        dy[TRIGGER_Q]=vq;
        dy[TRIGGER_V]=force-trigger_slope(y[TRIGGER_Q])-(3.*h+4.)*vq;
        dy[MOM]-=2.*trigger_lambda()*w.b*vq;
        dy[TRIGGER_WORK]=force*vq;
        dy[TRIGGER_HEAT]=heat;
        dy[TRIGGER_COMOV_HEAT]=a3*heat;
        dy[TRIGGER_EXPANSION]=3.*h*vq*vq;
        dy[PHI] = pi;""")
    change("dy[PSI_EM_WORK]=.5*a3*pi*w.dk*(w.x*w.x-w.b*w.b);",
           "dy[PSI_EM_WORK]=a3*(.5*pi*w.dk*(w.x*w.x-w.b*w.b)+force*vq);")
    change("a3*(pi*pi-driver_energy);", "a3*(pi*pi+vq*vq-driver_energy);")
    change('peak("driver_balance_error",std::pow(y[A_W],3)*driver_energy',
           'peak("driver_balance_error",y[TRIGGER_COMOV_HEAT]+std::pow(y[A_W],3)*driver_energy')
    change("dy[RAD] = w.gamma * pi * pi", "dy[RAD] = heat + w.gamma * pi * pi")
    change("std::pow(a, 4) * w.gamma * pi * pi;", "std::pow(a, 4) * (w.gamma * pi * pi + heat);")
    change("dy[SCALAR_TO_SHEET] = drive * w.dk;", "dy[SCALAR_TO_SHEET] = drive * w.dk - std::pow(a,4)*force*vq;")
    change("argc != 44", "argc != 45")
    change("    source_sheet.prescribed = ", """    trigger_mode=std::stoi(argv[44]);
    if(trigger_mode<0 || trigger_mode>2) throw std::runtime_error("Unknown trigger mode");
    source_sheet.prescribed = """)
    change("    double hot_start=-1.;", '    out["min_combined_potential"]=0.;  // Exact initial value.\n    double hot_start=-1.;')
    change('        std::cout << "@ "', '        potential+=trigger_excess(state[TRIGGER_Q]);\n        std::cout << "@ "')
    # Append to the native trace, keeping all inherited diagnostic columns in order.
    change("y[CHI_VEL],y[LOCAL_POSITION]};", """y[CHI_VEL],y[LOCAL_POSITION],
             y[TRIGGER_Q]/trigger_qb(),y[TRIGGER_V],y[TRIGGER_WORK],y[TRIGGER_HEAT],y[TRIGGER_EXPANSION],
             y[SHELL_IN],y[SHELL_OUT],y[RAD],trigger_excess(y[TRIGGER_Q])};""")
    # Test every accepted state, including the first state on the far side of the saddle.
    change("        const std::array<double,3> old_work", """        const double excess=trigger_excess(y[TRIGGER_Q]);
        const double old_v=height*step((y[PHI]-.004)/.008)[0]
             -prepare_height*step((y[PHI]-prepare_phi)/prepare_width)[0]
             -(height-prepare_height)*step((y[PHI]-fall_phi)/fall_width)[0];
        out["min_combined_potential"]=std::min(out["min_combined_potential"],old_v+excess);
        peak("trigger_balance_error",.5*y[TRIGGER_V]*y[TRIGGER_V]+excess+
            y[TRIGGER_HEAT]+y[TRIGGER_EXPANSION]-y[TRIGGER_WORK]);
        if(y[TRIGGER_Q]>=trigger_qb()) {
            out["first_saddle"]=1.;
            break;
        }
        const std::array<double,3> old_work""")
    output.write_text(source)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    prepare(parser.parse_args().output)
