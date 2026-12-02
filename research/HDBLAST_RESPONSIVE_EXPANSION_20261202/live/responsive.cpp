// Reuse the fixed-history executable's types, Maxwell splitting and collision law.
#include "kinetic_prelude.hpp"
#include "source.hpp"

namespace {
struct Geometry { double a, H, mu; };
struct Matter { double e,p,N,flux,neutral_e,neutral_p,gas_e,gas_p,em; };
struct Force { double H,mu; };

V read3(const std::array<double,14>& input, size_t start) {
    return {input[start],input[start+1],input[start+2]};
}

Matter stress(const Geometry& g,const neutral::Rates& src,const Wave& wave,V incident,
              const std::vector<Particle>& particles,double weight) {
    const double a=g.a, a2=a*a;
    const V E=(1./a2)*wave.e, B=(1./a2)*wave.b, out=E-incident;
    const double in2=dot(incident,incident), out2=dot(out,out), b2=dot(B,B);
    const double field=.5*K*(dot(E,E)+b2);
    double density=0., pressure=0.;
    for (const auto& particle:particles) {
        const double u2=dot(particle.u,particle.u);
        const double energy_a=std::sqrt(a2+u2);
        density+=energy_a;
        pressure+=u2/energy_a;
    }
    density*=weight/(a2*a2);
    pressure*=weight/(3.*a2*a2);
    return {src.energy+density+field,src.pressure+pressure+field/3.,
            in2+out2-.5*b2,in2-out2,src.energy,src.pressure,density,pressure,field};
}

Force gravity(const Geometry& g,const Matter& m) {
    const double a4=std::pow(g.a,4);
    return {(1.+m.e)*(1.-2.*m.e-3.*m.p)-1.-g.mu/a4-2.*m.N-g.H*g.H,
            -4.*a4*(g.H*m.N+(1.+m.e)*m.flux)};
}

neutral::State advance_source(neutral::State s, const neutral::Rates& k,double dt) {
    return {s.phi+dt*k.dphi,s.pi+dt*k.dpi,s.Y+dt*k.dY};
}

void append_record(std::ofstream& stream,double t,const Geometry& g,const Matter& m,
                   neutral::State s,const Wave& w,double born,double Y0,
                   double continuum_birth, double sampled_birth) {
    const double a2=g.a*g.a;
    const std::array<double,25> row={t,g.a,g.H,g.mu,m.e,m.p,m.N,m.flux,
        m.neutral_e,m.neutral_p,m.gas_e,m.gas_p,m.em,s.phi,s.pi,s.Y,born,
        w.e.x/a2,w.e.y/a2,w.e.z/a2,w.b.x/a2,w.b.y/a2,w.b.z/a2,continuum_birth,sampled_birth};
    if (!std::isfinite(g.H+g.a+g.mu+m.e+m.p+m.N+m.flux) || g.a<=0 || g.H<=0 || s.Y>Y0*(1.+1.e-13))
        throw std::runtime_error("History leaves the expanding branch or matter domain");
    stream.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
}


}

int main(int argc,char** argv) {
    if (argc!=7) throw std::runtime_error("Need control, pair rest, collision scale, seed, law, action/mass^4");
    const std::string control(argv[1]);
    const bool fixed=control=="fixed" || control=="archive";
    if (!fixed && control!="live" && control!="common_mass") throw std::runtime_error("Unknown control");
    const bool fixed_birth=control=="archive";
    auto table=read<14>("fields");
    auto reference=read<1>("geometry");
    const auto initial_state=read<4>("initial").front();
    const auto draws=read<3>("quantiles");
    const auto old_births=read<8>("archived_births");
    if (table.size()!=reference.size()) throw std::runtime_error("Input clocks disagree");
    const double weight=.5*std::stod(argv[2]), density=std::stod(argv[3]), action=std::stod(argv[6]);
    const int mode=2;
    const auto& initial=table.front();
    Geometry g{initial[1],reference[0][0],0.};
    neutral::State src{initial_state[0],initial_state[1],initial_state[2]};
    const double Y0=src.Y, e_parent=initial_state[3], parent_H=g.H;
    const double a0=g.a,a02=a0*a0;
    Wave wave{a02*read3(initial,2),a02*read3(initial,5)};
    std::vector<Particle> particles;
    particles.reserve(2*draws.size());
    size_t n=0, next=0;
    VectorCollisions collisions(2*draws.size(),density,std::stoull(argv[4]),2,"events",argv[5]);
    Budget budget;
    const V first_field=sum_fields(wave);
    double injection=0.,expansion=0.,residual=0.,continuum_birth=0.;
    int largest=0;
    auto input=neutral::evaluate(src,g.a,g.H,initial[4],action,Q);
    auto m=stress(g,input,wave,read3(initial,8),particles,weight);
    const double parent_mass=a02*a02*(parent_H*parent_H+1./a02-e_parent*(2.+e_parent));
    if(control=="common_mass") {
        g.mu=parent_mass;
        g.H=std::sqrt(m.e*(2.+m.e)+g.mu/(a02*a02)-1./a02);
    } else g.mu=a02*a02*(parent_H*parent_H+1./a02-m.e*(2.+m.e));
    double prev_ez=initial[4];
    std::ofstream trace("history",std::ios::binary);
    append_record(trace,initial[0],g,m,src,wave,0.,Y0,0.,0.);
    for(size_t j=1;j<table.size();++j) {
        auto l=table[j-1], r=table[j];
        const double step=r[0]-l[0];
        const Force k0=gravity(g,m);
        Geometry predicted{g.a+step*g.a*g.H+.5*step*step*g.a*(k0.H+g.H*g.H),
                           g.H+step*k0.H,g.mu+step*k0.mu};
        if(fixed) { predicted.a=r[1]; predicted.H=reference[j][0]; }
        l[1]=g.a; r[1]=predicted.a;
        const double ez=wave.e.z/(g.a*g.a);
        // Linear extrapolation of the local driver for the source RK stages.
        const double future_ez=j==1 ? ez : 2.*ez-prev_ez;
        prev_ez=ez;
        const double amid=.5*(g.a+predicted.a), hmid=.5*(g.H+predicted.H), emid=.5*(ez+future_ez);
        const auto k1=neutral::evaluate(src,g.a,g.H,ez,action,Q);
        const auto k2=neutral::evaluate(advance_source(src,k1,.5*step),amid,hmid,emid,action,Q);
        const auto k3=neutral::evaluate(advance_source(src,k2,.5*step),amid,hmid,emid,action,Q);
        const auto k4=neutral::evaluate(advance_source(src,k3,step),predicted.a,predicted.H,future_ez,action,Q);
        const neutral::State right={src.phi+step*(k1.dphi+2*k2.dphi+2*k3.dphi+k4.dphi)/6.,
                                    src.pi+step*(k1.dpi+2*k2.dpi+2*k3.dpi+k4.dpi)/6.,
                                    src.Y+step*(k1.dY+2*k2.dY+2*k3.dY+k4.dY)/6.};
        // Integrate the neutral energy removed in precisely the comoving normalization
        // used by the inherited particle injection ledger.
        continuum_birth -= step*(g.a*k1.R*k1.dY + 2.*amid*(k2.R*k2.dY+k3.R*k3.dY)
                         + predicted.a*k4.R*k4.dY)/6.;
        const double d_prev=Y0-src.Y,d_end=Y0-right.Y;
        if(d_end<d_prev || (!fixed_birth && d_end>=2.*weight*draws.size()))
            throw std::runtime_error("Population exhausted its sampled production domain");
        if (fixed_birth) {
            while(next<old_births.size() && old_births[next][0]<=r[0]) {
                const auto& b=old_births[next++];
                for(int sign:{1,-1}) particles.push_back({sign*V{b[5],b[6],b[7]},double(sign),b[0],b[1]});
            }
        } else {
            while(next<draws.size() && draws[next][0]<=d_end) {
                const auto& q=draws[next++];
                const double s=(q[0]-d_prev)/(d_end-d_prev);
                if(!(s>=0 && s<=1)) throw std::runtime_error("Noncausal particle birth");
                const double birth=l[0]+step*s, ab=g.a+s*(predicted.a-g.a);
                const neutral::State at{src.phi+s*(right.phi-src.phi),src.pi+s*(right.pi-src.pi),Y0-q[0]};
                const auto pack=neutral::evaluate(at,ab,g.H+s*(predicted.H-g.H),ez+s*(future_ez-ez),action,Q);
                const double pstar=std::sqrt(std::max(0.,(pack.R-1.)*(pack.R+1.)));
                const double mu=neutral::direction(pack.c,pack.d,pack.target,q[1]);
                const double tr=pstar*std::sqrt(std::max(0.,1.-mu*mu));
                const V u=ab*V{tr*std::cos(q[2]),tr*std::sin(q[2]),pstar*mu};
                for(int sign:{1,-1}) particles.push_back({sign*u,double(sign),birth,ab});
            }
        }
        // Generated verbatim from the inherited K-matrix kinetic substep by run.py.
        #include "particle_step.inc"
        src=right;
        input=neutral::evaluate(src,r[1],predicted.H,wave.e.z/(r[1]*r[1]),action,Q);
        m=stress(predicted,input,wave,read3(r,8),particles,weight);
        const Force k_next=gravity(predicted,m);
        g={predicted.a,fixed?reference[j][0]:g.H+.5*step*(k0.H+k_next.H),
           g.mu+.5*step*(k0.mu+k_next.mu)};
        append_record(trace,r[0],g,m,src,wave,n*weight,Y0,continuum_birth,injection);
    }
    collisions.save("counts");
    double gas_energy=0.;
    std::ofstream tracks("tracks",std::ios::binary);
    for(const auto& v:particles) {
        const std::array<double,4> row={v.sign,v.u.x/g.a,v.u.y/g.a,v.u.z/g.a};
        tracks.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
        gas_energy+=weight*energy(g.a,v.u);
    }
    std::ofstream ledger("ledger");
    ledger<<std::setprecision(17);
    for(V v:{first_field,sum_fields(wave),budget.incoming,budget.outgoing,budget.source_work,budget.current_work})
        ledger<<v.x<<" "<<v.y<<" "<<v.z<<"\n";
    ledger<<gas_energy<<" "<<injection<<" "<<expansion<<" "<<largest<<" "<<residual<<"\n";
    if(!trace || !ledger || !tracks || n!=particles.size())
        throw std::runtime_error("Incomplete geometry/particle output");
}
