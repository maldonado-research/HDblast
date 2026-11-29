#pragma once
#include <cstdint>
#include <random>
#include "angular.hpp"

class VectorCollisions {
    std::mt19937_64 rng;
    std::vector<unsigned> contacts;
    const double density, unlike_limit, like_limit;
    const bool pole_only, omit_band;
    std::ofstream tape;
    std::array<uint64_t,3> attempts{}, events{};
    double max_energy_error=0., max_momentum_error=0., max_pair_accept=0., max_angular_accept=0.;

    double uniform() { return (static_cast<double>(rng() >> 12)+.5)*0x1p-52; }

    static double shear(V p,double e) { return (p.z*p.z-dot(p,p)/3.)/e; }

    void encounter(Particle& left, Particle& right, double a, double time, unsigned i, unsigned j, int channel) {
        const V p=(1./a)*left.u, q=(1./a)*right.u;
        const double ep=energy(1.,p), eq=energy(1.,q), lp=length(p), lq=length(q);
        double minkowski=(1.+lp*lp+lq*lq)/(ep*eq+lp*lq);
        if (lp>0. && lq>0.) {
            const V d=(1./lp)*p-(1./lq)*q;
            minkowski+=.5*lp*lq*dot(d,d);
        }
        const double s=std::max(4.,2.*(1.+minkowski));
        vector_collision::Angular angular(s,ep*eq);
        const bool like=channel!=0;
        const double ratio=angular.local_envelope(like,pole_only)/(like?like_limit:unlike_limit);
        if (!(ratio>=0. && ratio<=1.+1e-13)) throw std::runtime_error("Global pair envelope exceeded");
        max_pair_accept=std::max(max_pair_accept,ratio);
        if (uniform()>=ratio) return;
        const double mu=angular.sample_envelope(like,pole_only,[this](){return uniform();});
        const double aratio=angular.kernel(mu,like,pole_only)/angular.angular_envelope(mu,like,pole_only);
        if (!(aratio>=0. && aratio<=1.+1e-13)) throw std::runtime_error("Angular envelope exceeded");
        max_angular_accept=std::max(max_angular_accept,aratio);
        if (uniform()>=aratio) return;
        const double root=std::sqrt(s), total=ep+eq;
        const V P=p+q, incoming=p-((ep+.5*root)/(total+root))*P;
        const V axis=(1./length(incoming))*incoming;
        const V ref=std::abs(axis.z)<.8? V{0.,0.,1.}:V{1.,0.,0.};
        const V perp=cross(axis,ref), e1=(1./length(perp))*perp, e2=cross(axis,e1);
        const double phi=2.*vector_collision::pi*uniform();
        const V side=std::cos(phi)*e1+std::sin(phi)*e2;
        const V star=(.5*root*angular.beta)*(mu*axis+std::sqrt(std::max(0.,1.-mu*mu))*side);
        const V next=star+(.5+dot(P,star)/(root*(total+root)))*P, other=P-next;
        const double en=energy(1.,next), eo=energy(1.,other);
        max_energy_error=std::max(max_energy_error,std::abs(en+eo-total)/total);
        max_momentum_error=std::max(max_momentum_error,length(next+other-P)/total);
        const double delta=shear(next,en)+shear(other,eo)-shear(p,ep)-shear(q,eq);
        const std::array<double,7> row={time,double(channel),root/vector_collision::M,a,total,delta,mu};
        // Artificial sensitivity run. Consume the same angle and azimuth even for a zeroed encounter.
        if (omit_band && channel==0 && row[2]>0.97851692957 && row[2]<0.98650347527) return;
        tape.write(reinterpret_cast<const char*>(row.data()),sizeof(row));
        left.u=a*next; right.u=a*other;
        ++events[channel]; ++contacts[i]; ++contacts[j];
    }

public:
    VectorCollisions(size_t count,double factor,uint64_t seed,bool isolated,const char* tape_file,bool remove_band=false):
        rng(seed),contacts(count,0),density(factor),unlike_limit(vector_collision::global_envelope(false,isolated)),
        like_limit(vector_collision::global_envelope(true,isolated)),pole_only(isolated),omit_band(remove_band),tape(tape_file,std::ios::binary) {
        if (!tape) throw std::runtime_error("Could not open collision tape");
    }

    void step(std::vector<Particle>& p,size_t n,double weight,double left,double right,double a) {
        if (n==0 || density==0.) return;
        if (n%2!=0) throw std::runtime_error("Unpaired births");
        const size_t N=n/2;
        // N*N unlike ordered choices; ++ and -- each carry the incoming 1/2 factor.
        // Reject each like self-pair, so exactly N*(N-1)/2 candidates remain per sign.
        const double limit=unlike_limit+like_limit;
        const double rate=N*density*(n*weight)*limit/(a*a*a);
        double offset=0.;
        while ((offset-=std::log(uniform())/rate)<right-left) {
            int channel=0;
            if (!pole_only && uniform()*limit>=unlike_limit) channel=uniform()<.5?1:2;
            const size_t ip=2*size_t(uniform()*N)+(channel==2);
            const size_t iq=2*size_t(uniform()*N)+(channel!=1);
            if (ip==iq || p[ip].birth>left+offset || p[iq].birth>left+offset) continue;
            ++attempts[channel];
            encounter(p[ip],p[iq],a,left+offset,ip,iq,channel);
        }
    }

    void save(const char* file) {
        tape.flush();
        std::ofstream out(file);
        const size_t hit=std::count_if(contacts.begin(),contacts.end(),[](unsigned v){return v>0;});
        out<<std::setprecision(17);
        for (auto x:attempts) out<<x<<" ";
        for (auto x:events) out<<x<<" ";
        out<<double(hit)/contacts.size()<<" "<<max_energy_error<<" "<<max_momentum_error<<" "<<max_pair_accept
           <<" "<<max_angular_accept<<"\n";
        if(!out || !tape) throw std::runtime_error("Incomplete collision output");
    }
};
