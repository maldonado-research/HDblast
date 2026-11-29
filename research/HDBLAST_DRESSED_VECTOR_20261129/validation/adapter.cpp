// Use the production proposal unchanged for independent numerical controls.
#include "envelope.hpp"
#include <cstddef>
#include <cstdint>
#include <memory>
#include <random>

using hd29_dressed::Table;
using vector_collision::Angular;
using dressed_collision::Law;
std::unique_ptr<Table> selected;

extern "C" {
void set_table(const char* path) {
    selected = std::make_unique<Table>(path);
}
bool detects_overflow(double energy) {
    try {
        selected->at(energy*energy,0);
    } catch (const std::domain_error&) {
        return true;
    }
    return false;
}
void eval_points(double s,double ep_eq,unsigned n,const double* z,double* rates,
                 double* bounds,double* local,double* global) {
    for (unsigned model=1;model<=2;++model) {
        Law law(*selected,model);
        Angular pair(s,ep_eq);
        *local=law.local_envelope(pair,false);
        *global=law.unlike_limit;
        for (unsigned i=0;i<n;++i) {
            rates[(model-1)*n+i]=law.kernel(pair,z[i],false);
            bounds[i]=law.angular_envelope(pair,z[i],false);
        }
    }
}
void draws(double s,unsigned attempts,unsigned seed,unsigned* bins,double* worst_fraction) {
    const double edges[]={-.5,0.,.5,.9,.99,.999,.9999};
    Angular pair(s,s/4.);
    for (unsigned model=1;model<=2;++model) {
        Law law(*selected,model);
        std::mt19937_64 rng(seed);
        auto u=[&]() { return (static_cast<double>(rng()>>12)+.5)*0x1p-52; };
        for (unsigned i=0;i<attempts;++i) {
            const double z=law.sample_envelope(pair,false,u);
            const double rate=law.kernel(pair,z,false);
            const double ratio=rate/law.angular_envelope(pair,z,false);
            *worst_fraction=std::max(*worst_fraction,ratio);
            if (u()<ratio) {
                auto bin=std::lower_bound(edges,edges+7,z)-edges;
                ++bins[(model-1)*8+bin];
            }
        }
    }
}
}
