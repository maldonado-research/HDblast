// C++17. Input and output are private numeric streams used by replay.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

using State = std::array<double, 12>;
enum { A, phase, L, V, B, trace, exp1, exp3, w10, logt, charge, entropy };
constexpr double d = .01;
const double pi = std::acos(-1.0);

State shift(State y, const State &dy, double h) {
    for (size_t i=0; i<y.size(); ++i) y[i] += h*dy[i];
    return y;
}

struct Model {
    double R, beta, de, p, cos0, te, Qe;
    enum Profile { fixed, exponential, power, crossing, charged, off } mode;
    State rhs(double t, const State &z) const {
        double s=std::sin(z[phase]), c=std::cos(z[phase]);
        double C=std::exp(4*z[A]+z[L]);
        double H=R*std::exp(-2*z[A])*std::sqrt(beta+(1-beta)*(C+z[V]));
        double S=0;
        if (mode==crossing) S=1;
        if (mode==exponential && t<50*p) S=std::exp(-t/p);
        if (mode==power) {
            double a=std::exp(.5*z[L])*c/cos0;
            if (std::abs(a)>1+1e-10) throw std::runtime_error("field overshoot");
            S=std::pow(a*a,p);
        }
        double hidden=de*S, rate=hidden+d*(1-S), drag=3*H+rate;
        double heat=2*rate*C*s*s;
        State f{H,1-drag*s*c,-2*drag*s*s,heat,2*hidden*C*s*s,
                H*C*(4-6*s*s)};
        if (mode==fixed && t<500) {
            f[exp1]=heat*std::exp(-t);
            f[exp3]=heat*std::exp(-t/3);
            f[w10]=heat*std::exp(-t/10);
        }
        if (mode==charged) {
            // Smoothly reduce the mobility. Here S above is zero, so remove
            // the corresponding part of the visible source before adding heat.
            double u=std::clamp((1-std::exp(.5*z[L])*c/cos0)/p,0.,1.);
            double a=(1-u)*(1-u)*(1+2*u);
            double q=te*std::exp(z[logt]), r=beta/(1-beta);
            double w=r+z[B]; // hidden comoving radiation divided by E_e
            double Q=Qe*std::exp(-2*z[A])*std::sqrt(w/r)*(q/te)
                     *std::pow((1+2*te)/(1+2*q),1.5);
            double X=std::sqrt(1.5*Q*C/w)*s;
            double j=((1+2*q)*X-3*q)/(1-q);
            if (!(0<q && q<1 && j>0 && s>0 && c>0))
                throw std::runtime_error("charged transition left tested branch");
            double drag_term=H*std::sqrt(6*Q*w/C)*j*a;
            double gain=2*C*s*drag_term;
            f[phase]-=c*(drag_term-d*a*s);
            f[L]-=2*s*(drag_term-d*a*s);
            f[V]=heat*(1-a)+gain;
            f[B]=gain;
            f[charge]=3*H*a*j;
            f[entropy]=j*f[charge];
            f[logt]=2*(1-j)*f[charge];
        }
        return f;
    }
    State advance(double t, const State &z, double h) const {
        State a=rhs(t,z);
        State b=rhs(t+h/2,shift(z,a,h/2));
        State c=rhs(t+h/2,shift(z,b,h/2));
        State e=rhs(t+h,shift(z,c,h));
        State out=z;
        for (size_t i=0; i<z.size(); ++i)
            out[i]+=h/6*(a[i]+2*b[i]+2*c[i]+e[i]);
        return out;
    }
    double locate(double t, const State &z, double h, int component, double target) const {
        double lo=0,hi=h;
        for (int i=0;i<44;++i) {
            double m=.5*(lo+hi);
            if (advance(t,z,m)[component]<target) lo=m;
            else hi=m;
        }
        return hi;
    }
    void run(double h, double budget) {
        double t=0, tz=0,tu=0,vz=0,vu=0,limit=0;
        State z{0,std::asin(std::sqrt((1-2*beta)/(3*(1-beta))))};
        cos0=std::cos(z[phase]);
        double completed=0,v_off=0,dt=h;
        if (mode==exponential) dt=std::min(h,h*p);
        if (mode==power) dt=std::min(h,h/p);
        while (t<36/d) {
            double step=std::min(36/d-t,t<1?dt:h);
            if (mode==charged) step=std::min(step,h*p/2);
            State next=advance(t,z,step);
            if (mode==charged && std::exp(.5*next[L])*std::cos(next[phase])<=cos0*(1-p)) {
                double lo=0,hi=step;
                for (int i=0;i<44;++i) {
                    double mid=.5*(lo+hi);
                    State trial=advance(t,z,mid);
                    if (std::exp(.5*trial[L])*std::cos(trial[phase])>cos0*(1-p)) lo=mid;
                    else hi=mid;
                }
                next=advance(t,z,hi);
                step=hi;
                mode=off;
                completed=t+step;
                v_off=next[V]-next[B];
            }
            if ((mode==fixed || mode==crossing) && !tz && next[phase]>=pi/2) {
                double r=locate(t,z,step,phase,pi/2);
                tz=t+r;
                State cross=advance(t,z,r);
                vz=cross[V];
                if (mode==crossing) {
                    mode=off;
                    next=advance(tz,cross,step-r);
                }
            }
            if (mode==fixed && !tu && next[phase]>=pi) {
                double r=locate(t,z,step,phase,pi);
                tu=t+r;
                vu=advance(t,z,r)[V];
            }
            if (mode==fixed && !limit && next[V]>=budget)
                limit=t+locate(t,z,step,V,budget);
            t+=step;
            z=next;
        }
        double C=std::exp(4*z[A]+z[L]);
        double H=R*std::exp(-2*z[A])*std::sqrt(beta+(1-beta)*(C+z[V]));
        double error=std::abs((C+z[V])/(1+z[trace])-1);
        for (double v : {z[V],z[B],z[A],C,H,error,tz,tu,vz,vu,limit,
                         z[exp1],z[exp3],z[w10],completed,z[logt],z[charge],z[entropy],v_off})
            std::cout << v << ' ';
        std::cout << '\n';
    }
};

int main() {
    std::cout << std::setprecision(17);
    Model m{};
    double budget,h;
    std::string kind;
    while (std::cin >> m.R >> m.beta >> m.de >> m.te >> m.Qe >> budget >> kind >> m.p >> h) {
        if (kind=="fixed") m.mode=Model::fixed;
        else if (kind=="exp") m.mode=Model::exponential;
        else if (kind=="pow") m.mode=Model::power;
        else if (kind=="zero") m.mode=Model::crossing;
        else if (kind=="charged") m.mode=Model::charged;
        else return 2;
        m.run(h,budget);
    }
    return std::cin.eof()?0:1;
}
