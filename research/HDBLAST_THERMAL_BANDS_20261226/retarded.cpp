// Eulerian outgoing-null transport. See retarded.md for units and assumptions.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
#include <stdexcept>
#include <string>

namespace {
using std::sqrt;
using std::exp;
using std::abs;
using std::min;
using std::max;
using std::vector;
constexpr int cap=16;
constexpr double e=1.8, lambda=9./8, z0=.40539201703575862, first=3.671418026706;
constexpr double pi=3.14159265358979323846;
const double A=sqrt(1+e*e), g=3*A/e-e/A, s0=(A-sqrt(A*A-8/(e*e)))/(2*e), C=g/s0-8;
double sq(double x){return x*x;}
void need(bool ok){if(!ok) throw std::runtime_error("Transport check failed");}

struct Beam {
    double q,w;
};
vector<Beam> directions(int n){
    vector<Beam> beams;
    double sum=0;
    for(int i=0;i<n;++i){
        double x=std::cos(pi*(i+.75)/(n+.5)),d=0;
        for(int k=0;k<16;++k){
            double a=1,b=x;
            for(int j=2;j<=n;++j){
                double t=((2*j-1)*x*b-(j-1)*a)/j;
                a=b;b=t;
            }
            d=n*(a-x*b)/(1-x*x);
            x-=b/d;
            if(abs(b/d)<5e-16) break;
        }
        double y=(1+x)/2, w=3*y*y/((1-x*x)*d*d);
        beams.push_back({y*y*y,w});sum+=w;
    }
    need(abs(sum-1)<5e-14);
    return beams;
}

// Analytic integral of 1/b(s), the source retarded time.
double emission(double u){
    const double D=8*A-2*e*g;
    double s=1.55*u;
    for(int i=0;i<7;++i){
        double b=A-2*e*g/(8+C*exp(g*s));
        double f=8*s/D+(1/A-8/D)/g*std::log((D+A*C*exp(g*s))/(D+A*C));
        s-=(f-u)*b;
    }
    double b=A-2*e*g/(8+C*exp(g*s));
    return sq(e)*(A*A-b*b);
}

struct Medium {
    double m=0.,eta=0.;
};
struct Cell {
    Medium ray[cap];
    double psi=0.,corr=0.;
};
struct Wall {
    double u=0.,age=0.,B=0.,light=0.,heat=0.,work=0.,loss=0.,accel=0.;
};
struct Solution {
    vector<Cell> field;
    Wall wall;
    explicit Solution(int n):field(n){}
};

struct Stream {
    double slope,d,advance,cosine,jac;
};
// Optional ramp. Advect 8-s instead of a mass label to avoid the
// zero Jacobian of the physical mass at the start of a smooth launch.
struct Source {
    double m,jac;
    explicit Source(double label){
        double s=8-label;
        double w=s<=0?0:s>=.1?1:sq(std::sin(5*pi*s));
        double u=s<=0?0:s>=.1?s-.05:(s-.1/pi*std::sin(10*pi*s))/2;
        double sigma=g/(8+C*exp(g*u)), b=A-2*e*sigma;
        m=s<=0?8:sq(e)*(A*A-b*b);
        jac=4*e*e*e*b*w*sigma*(g-8*sigma);
    }
};
double ramp_label(double u){
    auto speed=[](double s){
        return sqrt(A*A-Source(8-s).m/sq(e));
    };
    double s=0;
    int n=1+int(abs(u)*4000);
    double h=u/n;
    for(int i=0;i<n;++i){
        double a=speed(s),b=speed(s+h*a/2),c=speed(s+h*b/2),d=speed(s+h*c);
        s+=h*(a+2*b+2*c+d)/6;
    }
    return 8-s;
}

struct Solver {
    int n,K,Nx;
    bool ramp;
    double qshift;
    double du,delta,band,offset;
    vector<Beam> beams;
    double error=0,accError=0,drift=0,heatError=0;
    Solution base,tmp,k1,k2,k3,k4;

    Solver(int N,int k,int nx,double d,double w,bool smooth,bool shifted):
        n(N),K(k),Nx(nx),ramp(smooth),qshift(shifted?1e-8:0.),
        du(.51/(n-1)),delta(d),band(w),offset(.020),beams(directions(k)),
        base(n),tmp(n),k1(n),k2(n),k3(n),k4(n){
        need(k>=2 && k<=cap && n>=256);
        for(int l=0;l<n;++l){
            double m=ramp?ramp_label(l*du-offset):emission(l*du-offset);
            for(int i=0;i<K;++i) base.field[l].ray[i].m=m;
        }
        base.wall.accel=lambda+sqrt(lambda*lambda-(1+sq(z0)-8*sq(sq(z0))));
        base.wall.B=4/base.wall.accel;
    }

    Stream sample(const Medium& p,double q,double F) const {
        double physical=p.m,jac=1;
        if(ramp){
            Source v(p.m);
            physical=v.m;
            jac=v.jac;
        }
        double b2=A*A-physical/sq(e),sigma=(A-sqrt(b2))/(2*e),J=sigma*(g-8*sigma);
        double s=ramp?8-p.m:std::log((g/sigma-8)/C)/g,deficit=0;
        if(s>.52 && s<.697){
            double h=s<.6?std::sin(pi*(s-.52)/.16):s>.635?std::sin(pi*(.697-s)/.124):1.;
            deficit=delta*sq(sq(h));
        }
        double sin2=deficit*(2-deficit);
        double ratio=.10278215/sigma;
        double width=band*1.01*J/4000*sq(ratio)*sqrt(ratio);
        // The optional offset translates the entire q band at unchanged width.
        double l=std::cbrt(sin2*sqrt(sin2)+qshift+q*width);
        double scale=exp(p.eta);
        double L=sq(e*l/scale)/b2;
        double c=sqrt(1-L*F);
        need(c>.9 && c<=1);
        return {scale,sq(1-c)/c,L/(c*(1+c)),c,jac};
    }
    double mass(const Cell& c) const {
        double m=8+c.corr;
        for(int i=0;i<K;++i){
            double a=c.ray[i].m;
            m+=beams[i].w*(ramp?Source(a).m-8:min(a-8,0.));
        }
        return m;
    }

    // Evolve the difference from the current sum of advected mass labels.
    // Unpopulated labels still travel, with zero weight until their first ray.
    void bulk(double x,const vector<Cell>& v,vector<Cell>& out){
        const double z=1/e-x,z4=sq(sq(z));
        for(int l=0;l<n;++l){
            const auto& b=v[l];
            auto& dst=out[l];
            double F=1+sq(z)-z4*mass(b),a=exp(-b.psi),M=0,R=0,corr=0;
            double d[cap];
            for(int i=0;i<K;++i){
                const auto& p=b.ray[i];
                auto grad=[&](double Medium::*f){
                    auto get=[&](int j){return v[l+j].ray[i].*f;};
                    if(l<2){
                        // Ghost cells before launch. Continue the source slope in vacuum.
                        need(p.m>8);
                        if(ramp) return f==&Medium::m?-sqrt(A*A-8/sq(e)):0.;
                        double b=sqrt(A*A-p.m/sq(e)),sigma=(A-b)/(2*e);
                        return f==&Medium::m?-4*e*e*e*b*b*sigma*(g-8*sigma):0.;
                    }
                    if(l>=n-2) return (3*get(0)-4*get(-1)+get(-2))/(2*du);
                    return (get(-2)-8*get(-1)+8*get(1)-get(2))/(12*du);
                };
                auto r=sample(p,beams[i].q,F);
                double m=grad(&Medium::m);
                double V=r.advance*a;
                need(m<0 && .55*V/(Nx*du)<.8);
                dst.ray[i]={-V*m,-V*grad(&Medium::eta)};
                d[i]=r.d;
                if(p.m<=8){
                    double rate=-beams[i].w*r.slope*a*m*r.jac;
                    M+=rate;R+=rate*d[i];
                    corr+=rate*r.advance*(1-1/r.slope);
                }
            }
            double factor=z4/(2*sq(F));
            dst.corr=corr;dst.psi=factor*R;
            for(int i=0;i<K;++i) dst.ray[i].eta+=factor*(d[i]*M-R);
        }
    }

    // Local cubic interpolation in u, including its analytic derivative.
    Cell lookup(const Solution& sol,double* dm) const {
        double q=(sol.wall.u+offset)/du;
        int l=int(q);
        need(l>2 && l<n-3);
        double t=q-l;
        Cell v;
        std::fill(dm,dm+K,0.);
        for(int j=-1;j<=2;++j){
            double w=1,d=0;
            for(int i=-1;i<=2;++i) if(i!=j){
                d=(d*(t-i)+w)/(j-i);w*=(t-i)/(j-i);
            }
            const auto& b=sol.field[l+j];
            v.psi+=w*b.psi;v.corr+=w*b.corr;
            for(int i=0;i<K;++i){
                v.ray[i].m+=w*b.ray[i].m;
                v.ray[i].eta+=w*b.ray[i].eta;
                dm[i]+=d*b.ray[i].m/du;
            }
        }
        return v;
    }

    // Reconstruct the wall algebraically from B=Y+m/(2W), W=S+H.
    struct Local {
        double z,m,F,W,H,S,Y;
        Local(double x,double mu,double B){
            z=1/e-x;m=mu;F=1+sq(z)-m*sq(sq(z));
            double P=lambda+B*sq(sq(z));
            W=P+sqrt(sq(P)-1-sq(z));
            H=(W-F/W)/2; S=W-H;
            Y=B-m/(2*W);
        }
    };

    Wall receive(double x,const Solution& sol,int active,double* cut=nullptr){
        double dm[cap];
        Cell b=lookup(sol,dm);
        const Wall& p=sol.wall;
        auto [z,m,F,W,H,S,Y]=Local(x,mass(b),p.B);
        double dt=1/(H*z),da=exp(-b.psi),u=da/(H*W);
        double y=0,loss=0,ang=0;
        for(int i=0;i<K;++i){
            auto r=sample(b.ray[i],beams[i].q,F);
            double speed=-dm[i]*(u-da*r.advance);
            need(speed>0 && S*r.cosine>H);
            if(i>=K-active){
                double rate=beams[i].w*r.slope*speed*r.jac;
                double inc=rate*(S-H*r.cosine)/(2*F);
                loss+=rate;y+=inc;ang+=inc*(S+H)*(1-r.cosine)/(S-H*r.cosine);
            } else if(cut && i==K-active-1){
                *cut=min(*cut,max(1e-13,(b.ray[i].m-8)/speed));
            }
            if(cut) drift=max(drift,abs(b.ray[i].eta));
        }
        double accel=(2*(sq(lambda)-1)-2*sq(p.accel-lambda)-sq(z))*dt+sq(sq(z))*ang;
        if(cut){
            error=max(error,abs(m-8+p.loss));
            accError=max(accError,abs(S+H-p.accel));
            heatError=max(heatError,abs(z*Y+p.work-p.heat));
        }
        double Wdot=(2*(sq(lambda)-1)-2*sq(W-lambda)-sq(z))*dt+sq(sq(z))*ang;
        double Bdot=H*ang/W-m*Wdot/(2*sq(W));
        return {u,dt,Bdot,4*z*sq(z)*Y,z*y,Y,loss,accel};
    }

    void next(Solution& dst,const Solution& k,double h,bool end=false){
        auto advance=[&](Wall& out,const Wall& start,const Wall& slope){
            auto step=[&](double Wall::*f){
                if(end) return start.*f+h/6*(k1.wall.*f+2*k2.wall.*f+2*k3.wall.*f+slope.*f);
                return start.*f+h*(slope.*f);
            };
            out={step(&Wall::u),step(&Wall::age),step(&Wall::B),step(&Wall::light),
                 step(&Wall::heat),step(&Wall::work),step(&Wall::loss),step(&Wall::accel)};
        };
        advance(dst.wall,base.wall,k.wall);
        for(int l=0;l<n;++l){
            auto& a=dst.field[l];
            const auto& b=base.field[l];
            const auto& c=k.field[l];
            auto step=[&](double Cell::*f){
                if(end) return b.*f+h/6*(k1.field[l].*f+2*k2.field[l].*f+2*k3.field[l].*f+c.*f);
                return b.*f+h*(c.*f);
            };
            a.corr=step(&Cell::corr);a.psi=step(&Cell::psi);
            for(int i=0;i<K;++i){
                auto one=[&](double Medium::*f){
                    if(end) return b.ray[i].*f+h/6*(k1.field[l].ray[i].*f+2*k2.field[l].ray[i].*f+
                                                 2*k3.field[l].ray[i].*f+c.ray[i].*f);
                    return b.ray[i].*f+h*(c.ray[i].*f);
                };
                a.ray[i]={one(&Medium::m),one(&Medium::eta)};
            }
        }
    }

    void run(){
        double x=0,dx=.55/Nx, xp=1/e-z0;
        int active=band==0?K:0;
        auto step=[&](double h,bool on){
            bulk(x,base.field,k1.field);
            if(on && active<K && h<dx){
                // Refine the predicted first encounter using one Euler step.
                next(tmp,k1,h);
                double dm[cap];
                Cell b=lookup(tmp,dm);
                int i=K-active-1;
                double speed=-dm[i]*k1.wall.u;
                h=max(1e-13,h+(b.ray[i].m-8)/speed);
            }
            auto stage=[&](double t,const Solution& a,Solution& b){
                next(tmp,a,t);
                bulk(x+t,tmp.field,b.field);
                if(on) b.wall=receive(x+t,tmp,active);
            };
            stage(h/2,k1,k2);stage(h/2,k2,k3);stage(h,k3,k4);
            next(base,k4,h,true);x+=h;
        };
        while(x<xp-1e-14) step(min(dx,xp-x),false);
        double startR=0;
        for(double goal:{first-1,first,first+1}){
            base.wall.light=0;
            while(base.wall.age<goal-1e-11){
                double h=dx;
                k1.wall=receive(x,base,active,&h);
                double dt=goal-base.wall.age;
                if(active<K){
                    // First encounters occur very near the vacuum reference ray.
                    if(h<dx) {
                        step(h,true);
                        ++active;
                        continue;
                    }
                }
                if(dt<.1) h=min(h,dt/k1.wall.age*(1-.75*dt));
                step(h,true);
            }
            need(active==K && abs(base.wall.age-goal)<1e-9);
            auto& b=base.wall;
            double dm[cap];
            const auto L=Local(x,mass(lookup(base,dm)),b.B);
            double z=L.z,R=L.Y*sq(sq(z));
            // Integration by parts avoids quadrature of the leading label derivative.
            std::cout<<" "<<b.light+R-startR<<" "<<R<<" "<<b.work+z*L.Y<<" "<<b.work<<" "<<z;
            startR=R;
        }
        std::cout<<" "<<error<<" "<<accError<<" "<<heatError<<" "<<drift<<"\n";
    }
};
}

int main(int argc,char** argv){
    need(argc==6 || ((argc==7 || argc==8) && std::string(argv[6])=="ramp"));
    if(argc==8) need(std::string(argv[7])=="shift");
    int n=std::stoi(argv[1]),k=std::stoi(argv[2]),nx=std::stoi(argv[3]);
    double d=std::stod(argv[4]),w=std::stod(argv[5]);
    need(n>=256 && n<=12000 && k>=2 && k<=cap && nx>=160 && nx<=5000);
    need(d>=0 && d<=.005 && w>=0 && w<=5);
    std::cout<<std::setprecision(14)<<n<<" "<<k<<" "<<nx<<" "<<d<<" "<<w;
    if(argc==8) need(w>0);
    Solver s(n,k,nx,d,w,argc>=7,argc==8);
    s.run();
}
