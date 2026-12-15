// Homogeneous momentum transport after an imposed start of narrow production.
// Each cell crosses at its logarithmic midpoint. Natural units with m=1.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

constexpr double pi=3.14159265358979323846, g=5.1e-7, gs=106.75, N=160;
constexpr double B=4./7*10.75; // multiply by the entropy factor at output
struct Cell {double f=0, p=0, E=0, w=0;};
struct Run {
    bool fine_grid=false;
    int steps,lo,hi;
    double mu,eta,h,kappa,cap,tc,W,S,V=0,beta;
    string channel;
    vector<Cell> bins;
    double inverse=0,maxIn=0,freeErr=0,peakT=0;
    Run(int j, double mass, double rate, string mode, double start,
        double hidden, double b, int left, int right):
        steps(j),lo(-left*j),hi((14+right)*j),mu(mass),eta(rate),h(1./j),
        kappa(sqrt(1-4*mu*mu)),cap(pow(kappa,3)/b),
        tc(pow(90/(gs*pi*pi)*N*b/(24*pi*pi),.25)),
        W(hidden*start*start),S(start*start-W),beta(b),
        channel(mode),bins(hi-lo) {}
    // Dimensionless comoving energy weight at n=ln(a). The log cell length is h.
    double gas(double n){
        double D=0, a=exp(n), p0=.5*kappa, weight=2*cap*h*pow(a,4);
        for(int j=lo;j<hi;j++){
            auto &c=bins[j-lo];
            double x=exp((j+.5)*h-n);
            c.p=p0*x;
            c.E=sqrt(c.p*c.p+mu*mu);
            c.w=weight*x*x*x*c.E;
            D+=c.w*c.f;
        }
        return D;
    }
    // Angle averages with cancellation-safe lower daughter energies.
    double statistical(const Cell &c,double T,double L,double A,double root){
        double d=c.p*root, u=.5*(1+L*L-A*A), v=1-u;
        double le=(L*L*c.E*c.E+.25*mu*mu*root*root)/(u*c.E+.5*d);
        double bo=(A*A*c.E*c.E+.25*mu*mu*root*root)/(v*c.E+.5*d);
        if(d<1e-6*T)
            return 1-1/(exp(min(700.,u*c.E/T))+1)+1/expm1(min(700.,v*c.E/T));
        double x=-expm1(-d/T);
        double f=log1p(-x/(1+exp(min(le/T,700.))));
        double b=log1p(x/expm1(min(bo/T,700.)));
        return 1+(T/d)*(f+b);
    }
    // Freeze a,H at the collision. Evaluate equilibrium, thresholds and
    // statistical factors at a common trial bath energy. No chemical potentials.
    double change(double R,double a,double q,bool commit=false,double gap=-1){
        double T=tc*sqrt(sqrt(R))/a, z=T/mu;
        bool thermal=channel=="thermal",vac=channel=="vacuum";
        double L=thermal?.2*z:0, A=thermal?.4*z:0;
        double root=sqrt(max(0.,(1-pow(A+L,2))*(1-pow(A-L,2))));
        if(gap>=0){
            root=gap*sqrt(1-pow(A-L,2));
        } else if(A+L>=1) return 0;
        double time=.5*h*eta*mu*mu/(g*q)*root*(1+L*L-A*A);
        double heat=0,gain=0;
        for(auto &c:bins){
            double K=1, target=0;
            if(!vac && T>0){
                if(c.E>55*T && c.f==0) continue;
                if(c.E<55*T) target=1/(exp(c.E/T)+1);
                K=statistical(c,T,L,A,root);
            } else if(c.f==0) continue;
            double decay=-expm1(-time*K/c.E);
            double df=(target-c.f)*decay;
            heat-=c.w*df;
            if(commit){
                if(df>0) gain+=c.w*df;
                c.f+=df;
                if(!(c.f>=0 && c.f<=1)) throw runtime_error("Pauli");
            }
        }
        if(commit) inverse+=gain;
        return heat;
    }
    // Implicit bath solve, with exact exponential relaxation in each cell.
    // The bracket preserves nonnegative energy even for stiff inverse decays.
    void collide(double D,double a,double q){
        if(channel=="vacuum"){ V+=change(0,a,q,true); return; }
        double limit=pow(a*mu/(.6*tc),4);
        if(channel=="thermal" && V>=limit) return;
        double first=change(V,a,q);
        if(first==0) return;
        double floor=first>=0?V:0, ceiling=first>=0?V+D:V;
        bool edge=channel=="thermal" && ceiling>limit*.96 && V+first>limit*.9;
        // Near the square-root threshold solve in minus the gap.
        auto r=[&](double x){return edge?limit*pow(1-x*x,2):x;};
        auto coord=[&](double y){return edge?-sqrt(max(0.,1-sqrt(y/limit))):y;};
        double low=coord(floor), high=coord(ceiling);
        double f0=-first, x0=coord(V), err=0, test=coord(max(0.,V+first));
        for(int j=0;j<75;j++){
            if(test<=low || test>=high || j>10 || !isfinite(test)) test=.5*(low+high);
            err=(r(test)-V)-change(r(test),a,q,false,edge?-test:-1);
            if(abs(err)<3e-13*(V+abs(r(test)-V)+1e-20)) break;
            if(err<0) low=test;
            else high=test;
            double x1=test-err*(test-x0)/(err-f0);
            x0=test; f0=err; test=x1;
        }
        if(!isfinite(err)||abs(err)>1e-9*(V+D+1e-18)) throw runtime_error("bath residual");
        freeErr=max(freeErr,abs(err)/(V+D+1e-25));
        double bath=V+change(r(test),a,q,true,edge?-test:-1);
        if(!(bath>=0)) throw runtime_error("negative bath");
        V=bath;
    }
    void integrate(){
        cout<<setprecision(16);
        double a=1;
        for(int i=0;i<=14*steps;i++){
            double n=i*h;
            if(fine_grid || i%(steps/8)==0){
                double D=gas(n),Y=S+V+D,q=sqrt(Y+W)*exp(-2*n);
                cout<<n<<" "<<S/Y<<" "<<D/Y<<" "<<V/Y<<" "<<tc*sqrt(sqrt(V))*exp(-n)/mu
                    <<" "<<B*cbrt(10.75/gs)*W/Y<<" "<<q<<" "<<Y<<" "<<inverse<<" "<<peakT
                    <<" "<<maxIn<<" "<<freeErr<<"\n";
            }
            if(i==14*steps) break;
            a=exp(n+h/2);
            S*=exp(h/2);
            double D=gas(n+h/2),q=sqrt(S+V+D+W)/(a*a);
            double before=V;
            collide(D,a,q);
            D+=before-V;
            // Single passage. Hold H and the incoming occupation fixed while
            // integrating d(tau)/dn = -kappa/q (1-2f_in) (1-exp(-tau)).
            auto &c=bins[i-lo];
            double tau=beta*S/(kappa*kappa*q*pow(a,4));
            double depth=h*kappa/q*(1-2*c.f);
            double lost=S;
            if(tau>0){
                if(depth<0 || tau>200) throw runtime_error("outside parameter range");
                if(depth<1){
                    double diff=-log1p(-expm1(-tau)*expm1(-depth));
                    lost=S*min(1.,diff/tau);
                } else {
                    double t1=log1p(expm1(tau)*exp(-depth));
                    lost=S*max(0.,1-t1/tau);
                }
                if(lost>c.w*(1-c.f+1e-12)) throw runtime_error("shell overfill");
                lost=min(lost,(1-c.f)*c.w);
                maxIn=max(maxIn,c.f);
            }
            S-=lost;
            c.f+=lost/c.w;
            if(c.f>1+1e-12) throw runtime_error("sweep");
            D+=lost;
            collide(D,a,q);
            peakT=max(peakT,tc*sqrt(sqrt(V))/a/mu);
            S*=exp(h/2);
        }
    }
};
int main(int argc,char **argv){
    if(argc!=10 && argc!=11) return 2;
    Run r(stoi(argv[1]),stod(argv[2]),stod(argv[3]),argv[4],stod(argv[5]),
          stod(argv[6]),stod(argv[7]),stoi(argv[8]),stoi(argv[9]));
    r.fine_grid=argc==11;
    r.integrate();
}
