// Repeated mass crossings with a diagonal ensemble after each passage.
// Both the momentum grid and the background data are supplied by cycles.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double pi=3.14159265358979323846, M=2.435e18, g=5.1e-7;
constexpr int N=160, maxq=384;
// log(a), log(a^3 E_scalar / U_*^2), time, V, integrated trace, J, occupations
constexpr int base=6;
using State=std::array<double,base+maxq>;
using Rule=std::array<double,maxq>;
void check(bool b,const char *msg){if(!b) throw std::runtime_error(msg);}

struct Evolution {
    int nq, steps;
    Rule p{}, weight{};
    double K, amp, u0, hidden, lam;
    State x{}, temp{}, k1{}, k2{}, k3{}, k4{};
    double stress=0, monotone=0, zero_cost=0, min_change=1, max_change=-1;

    double gas(double a) const {
        // Used only at a mass zero.
        double v=0;
        for(int i=0;i<nq;++i) v+=weight[i]*p[i]*x[base+i];
        return amp*v/std::pow(a,4);
    }

    void rhs(double s, double c, const State &z, State &out) const {
        const double a=std::exp(z[0]), a3=a*a*a, a4=a*a3;
        const double E=u0*u0*std::exp(z[1])/a3;
        const double field=std::sqrt(E)*s, speed=std::sqrt(E)*c;
        const double m=K*field/u0, tau=lam*K*m*m;
        double number=0, energy=0, inverse=0;
        for(int i=0;i<nq;++i){
            const double f=z[base+i], w=weight[i]*f;
            const double q=p[i]/a, omega=std::sqrt(q*q+m*m);
            number+=w;
            energy+=w*omega;
            inverse+=w/omega;
            out[base+i]=-tau*f/omega;
        }
        const double rho=amp*energy/a3;
        const double force=amp/(2*a3)*(K/u0)*m*inverse;
        const double y=std::sqrt(E+rho+(z[3]+hidden)/a4);
        const double angle=1+3*y*s*c+field*force/E;
        check(angle>0.7,"angle stalled");
        out[0]=y;
        out[1]=3*y*(s*s-c*c)-2*speed*force/E;
        out[2]=1;
        out[3]=amp*a*tau*number;
        out[4]=a4*y*(E*(4*s*s-2*c*c)+2*field*force);
        out[5]=2*a4*y*field*field*(1+field*field-2*speed*speed+field*force);
        check(out[5]>=0, "J derivative");
        for(int i=0;i<base+nq;++i) out[i]/=angle;
    }

    void stage(int j, const State &k, double h, State &out) {
        for(int i=0;i<base+nq;++i) temp[i]=x[i]+h*k[i];
        double theta=pi*j/(2*steps);
        rhs(j==2*steps?0:std::sin(theta),std::cos(theta),temp,out);
    }

    void arc(){
        const double h=pi/steps;
        for(int j=0;j<steps;++j) {
            stage(2*j,k4,0,k1);
            stage(2*j+1,k1,h/2,k2);
            stage(2*j+1,k2,h/2,k3);
            stage(2*j+2,k3,h,k4);
            for(int i=0;i<base+nq;++i)
                x[i]+=h/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]);
        }
    }

    double kick(){
        const double a=std::exp(x[0]), E=u0*u0*std::exp(x[1]-3*x[0]);
        const double before=gas(a);
        const double ratio=pi*u0/(a*a*std::sqrt(E));
        double delta=0, vacuum=0;
        for(int i=0;i<nq;++i) {
            double &f=x[base+i];
            check(f>=0 && f<=1,"unphysical occupation");
            double prob=std::exp(-ratio*p[i]*p[i]);
            double df=prob*(1-2*f);
            delta+=weight[i]*p[i]*df;
            vacuum+=weight[i]*p[i]*prob;
            f+=df;
            check(f>=0 && f<=1,"unphysical production");
        }
        const double scale=amp/(std::pow(a,4)*E), cost=scale*delta;
        check(cost<1 && std::abs(scale*vacuum/(16*g/std::pow(pi,3))-1)<1e-9,
              "Gaussian energy or budget");
        x[1]+=std::log1p(-cost);
        const double error=std::abs((gas(a)-before)/E-cost);
        zero_cost=std::max(zero_cost,error);
        min_change=std::min(min_change,cost);
        max_change=std::max(max_change,cost);
        return cost;
    }

    void run(int id,double mass) {
        K=std::sqrt(std::sqrt(8*pi*g/N)*std::sqrt(6.)*M*u0/mass);
        amp=4*(8*pi*g)*u0*u0/(pi*pi);
        const double nu=(4./7)*10.75*std::cbrt(10.75/106.75);
        x.fill(0.);
        x[4]=x[5]=u0*u0+hidden;
        double last=x[5];
        for(int j=1;j<=64;++j) {
            const double debit=kick();
            arc();
            const double a=std::exp(x[0]), E=u0*u0*std::exp(x[1]-3*x[0]);
            const double a4=std::pow(a,4), rho=gas(a), r=E+rho+x[3]/a4;
            stress=std::max(stress,std::abs((a4*r+hidden)/x[4]-1));
            check(std::isfinite(r) && r>0 && a>1 && x[3]>=0,"bad state");
            monotone=std::max(monotone,std::abs((a4*r+hidden)/x[5]-1));
            check(a4*r+hidden>last, "zero ordering");
            last=a4*r+hidden;
            {
                std::cout<<id<<' '<<j<<' '<<x[2]<<' '<<a<<' '<<std::sqrt(E)<<' '
                         <<x[3]<<' '<<rho/r<<' '<<x[3]/(a4*r)<<' '<<nu*hidden/(a4*r)
                         <<' '<<K*std::sqrt(std::sqrt(E)/u0)<<' '<<debit<<' '
                         <<std::exp(x[1])<<'\n';
            }
        }
    }
};
}
int main(){
    Evolution e;
    std::cin>>e.nq>>e.steps;
    check(e.nq>0 && e.nq<=maxq && e.steps>=32,"grid size");
    std::cout<<std::setprecision(16);
    for(int i=0;i<e.nq;++i) std::cin>>e.p[i]>>e.weight[i];
    int id;
    double mass;
    while(std::cin>>id>>mass>>e.u0>>e.hidden>>e.lam) e.run(id,mass);
    std::cerr<<"trace "<<e.stress<<" J "<<e.monotone<<" debit "<<e.zero_cost<<" range "<<e.min_change<<' '<<e.max_change<<'\n';
    check(e.monotone<2.e-7 && e.stress<2.e-7 && e.zero_cost<1.e-16,"conservation");
}
