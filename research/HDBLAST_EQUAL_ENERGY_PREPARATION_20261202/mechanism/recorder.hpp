// The optional recorder runs after accepted parent steps. It never mutates the state.
#include <fstream>

struct ScalarRecord {
    using Row = std::array<double,18>;
    std::ofstream out;
    bool started = false;
    Row prev{};
    double last_written = -1.;

    ScalarRecord() {
        if (const char* name = std::getenv("HDBLAST_PREP_HISTORY")) {
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.open(name,std::ios::binary);
        }
    }

    void put(const Row& r) {
        if (r[0] > last_written) {
            out.write(reinterpret_cast<const char*>(r.data()),sizeof(r));
            last_written=r[0];
        }
    }

    void sample(double t, const vector<double>& y, const Values& w) {
        if (!out.is_open() || (!started && y[PHI] < .04)) return;
        if (!envelope_active) throw std::runtime_error("Scalar recorder passed the unaveraged drive");
        const auto osc=oscillator(y);
        const double phi=y[PHI], a=y[A_W], h=y[H], pi=y[PI];
        const double pot=height*step((phi-.004)/.008)[0]
            -prepare_height*step((phi-prepare_phi)/prepare_width)[0]
            -(height-prepare_height)*step((phi-fall_phi)/fall_width)[0];
        Row next={t,a,h,phi,pi,w.k,pot,w.x,w.b,osc.mass_ratio,
                  2*daughter_mass*y[COMOVING_PARENT_ACTION],y[DAUGHTER_REST],
                  0.,0.,0.,0.,0.,1.};
        if (!started) { prev=next; started=true; put(next); return; }
        const double dt=t-prev[0];
        const double a3=a*a*a, a3p=prev[1]*prev[1]*prev[1];
        const double dR=next[9]-prev[9];
        next[12]=prev[12]+.5*dt*(1/a3p+1/a3);
        next[13]=prev[13]+.25*((prev[7]*prev[7]-prev[8]*prev[8])+(w.x*w.x-w.b*w.b))*(w.k-prev[5]);
        next[14]=prev[14]-1.5*dt*(prev[2]*prev[4]*prev[4]+h*pi*pi);
        next[15]=prev[15]-.5*(prev[10]/a3p+next[10]/a3)*dR;
        next[16]=prev[16]+.5*(prev[10]*a3p+next[10]*a3)*dR;
        bool event=prev[4]*pi<=0 || (prev[11]==0 && next[11]>0);
        for (double g : {.05,.36,.37,.5265,.5285,.5295,.53}) {
            if ((prev[3]<g && phi>=g)||(prev[3]>g && phi<=g)) event=true;
        }
        const double stride=(phi>=.525 && phi<=.531) ? .0004 : .006;
        if (event) put(prev);
        if (event || t-last_written>=stride) put(next);
        prev=next;
    }

    ~ScalarRecord() { if (started) put(prev); }
};
