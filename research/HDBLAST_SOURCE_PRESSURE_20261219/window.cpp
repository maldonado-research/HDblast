// Finite exposures with a source proper-time pressure bound. C++17.
// The switch search uses analytic order bounds with floating-point ODE solves.
// The output is a numerical estimate, not interval arithmetic.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr double e=1.8, B=1.125, launch=0.50490940702548449;
constexpr double opening=3.671418026706, closing=opening+1.;
const double A=std::sqrt(1+e*e), C=2*A-1/A, g=3*A/e-e/A;
void check(bool ok) { if(!ok) throw std::runtime_error("window consistency failure"); }

// Source age u is independent. Tau is the wall's age on this ray.
enum Index {Sigma,Z,Y,Tau,Xi,Flux,Heat,Work,Count};
using State=std::array<double,Count>;
struct Point { double u; State v; };
struct Data {
    double s,z,b,mu,H,x,L,low;
    explicit Data(const State& v) : s(v[Sigma]), z(v[Z]), b(A-2*e*s),
        mu(e*e*(A*A-b*b)), H(0), x(0),
        L(2*e*b*b*(A-b)*(4*b-C)), low(s*(C/b-1)/3) {
        const double S=B+v[Y]*z*z*z*z;
        H=std::sqrt(S*S-1-z*z+mu*z*z*z*z);
        x=S+H;
    }
    double density(const State& v) const {return v[Y]*std::pow(z,4);}
    double cap() const {return L*std::pow(z,5)/(2*x*x);}
};

enum Mode {Full, Down, Off, Up};
struct Arc {
    Mode mode;
    double u0,p0,P;
    double pressure(double u, const Data& d) const {
        if(mode==Full) return d.s;
        if(mode==Off) return d.low;
        return p0+(mode==Up?P:-P)*(u-u0);
    }
    // Positive before the next pressure contact, zero at contact.
    double margin(const Point& y) const {
        const Data d(y.v);
        if(mode==Down) return pressure(y.u,d)-d.low;
        if(mode==Up) return d.s-pressure(y.u,d);
        return 1.;
    }
    State rhs(const Point& y) const {
        const Data d(y.v);
        const double f=3*d.b*(pressure(y.u,d)-d.low)/e;
        const double N=d.x/(d.z*d.b), gain=2*e*e*e*d.b*f/d.x;
        // Xi'=alpha/b. Heat and work per solid angle.
        return {-f,-d.H*d.x/d.b,gain,N,2*d.x*gain/d.L,
                d.z*d.z*d.z*d.z*gain,d.z*gain,d.H*N*d.z*y.v[Y]};
    }
};

Point rk(const Point& y, const Arc& arc, double h) {
    auto shifted=[&](const State& slope,double dt) {
        Point p=y;
        p.u+=dt;
        for(int i=0;i<Count;++i) p.v[i]+=dt*slope[i];
        return p;
    };
    State a=arc.rhs(y), b=arc.rhs(shifted(a,h/2));
    State c=arc.rhs(shifted(b,h/2)), d=arc.rhs(shifted(c,h));
    for(int i=0;i<Count;++i) a[i]=(a[i]+2*b[i]+2*c[i]+d[i])/6;
    return shifted(a,h);
}

// Fifth-order step by Richardson extrapolation of RK4.
Point step(Point y,const Arc& arc,double h) {
    Point coarse=rk(y,arc,h), mid=rk(y,arc,h/2), fine=rk(mid,arc,h/2);
    for(int i=0;i<Count;++i) fine.v[i]+=(fine.v[i]-coarse.v[i])/15;
    fine.u=y.u+h;
    return fine;
}

template<class F>
Point root(Point y,const Arc& arc,double h,F residual) {
    // Residual decreases through zero. Evaluate from the same start at each trial.
    double lo=0, hi=h, fl=residual(y), fh=residual(step(y,arc,h));
    check(fl>=0 && fh<=0);
    if(fl==0) return y;
    for(int i=0;i<55;++i) {
        double r=i<8?lo+(hi-lo)*(fl/(fl-fh)):(lo+hi)*.5;
        Point v=step(y,arc,r);
        double f=residual(v);
        if(std::abs(f)<1e-15 || hi-lo<2e-16) return v;
        if(f>0) {lo=r; fl=f;} else {hi=r; fh=f;}
    }
    throw std::runtime_error("event not located");
}

struct Trial {
    double turn,turn_u,at_turn,floor_age,at_open,cap_age;
    double mean,density,yield,heat,work,xi1,xi2,price;
};

struct Window {
    Point seed;
    double P,du,age,base;
    Window(double limit,int resolution):P(limit),du(1./resolution) {
        seed={0.,{(A-std::sqrt(A*A-8/(e*e)))/(2*e),.40539201703575862}};
        Arc arc{Full,0,0,0};
        while(seed.u<launch) seed=step(seed,arc,std::min(launch-seed.u,1./512));
        age=seed.v[Tau];
        Data d(seed.v);
        check(std::abs(age-2.2377428738681)<2e-11 && P>=d.s*(g-8*d.s)-2e-14);
        base=trial(age).mean;
        check(std::abs(base/8.39788543331e-7-1)<5e-8);
    }

    Trial trial(double turn) const {
        check(turn>=age && turn<=opening);
        Point y=seed;
        double floor_age=-1.,cap_age=-1.;
        Arc arc{Down,y.u,y.v[Sigma],P};
        auto advance=[&](double target) {
            while(y.v[Tau]+1e-14<target) {
                const Data now(y.v);
                // Restrict each trial increment in wall age as the clock stretches.
                double h=std::min(du,12*du*now.z*now.b/now.x);
                auto time=[&](const Point& v){return target-v.v[Tau];};
                auto gap=[&](const Point& v){return arc.margin(v);};
                Point end=step(y,arc,h);
                if(time(end)<=0) end=root(y,arc,h,time);
                if(gap(end)<=0) {
                    end=root(y,arc,end.u-y.u,gap);
                    if(arc.mode==Down) {arc.mode=Off; floor_age=end.v[Tau];}
                    else {check(arc.mode==Up); arc.mode=Full; cap_age=end.v[Tau];}
                }
                check(end.u>=y.u && end.v[Z]>0);
                y=end;
                const Data d(y.v);
                double p=arc.pressure(y.u,d);
                check(p>=d.low-1e-12 && p<=d.s+1e-12);
            }
            check(std::abs(y.v[Tau]-target)<1e-11);
        };
        auto fraction=[&]() {
            const Data d(y.v);
            double v=(arc.pressure(y.u,d)-d.low)/(d.s-d.low);
            return std::clamp(v,0.,1.);
        };
        advance(turn);
        double turn_u=y.u, at_turn=fraction();
        if(turn==age) {arc.mode=Full; cap_age=age;}
        else arc={Up,y.u,arc.pressure(y.u,Data(y.v)),P};
        advance(opening);
        const double at_open=fraction(), xi1=y.v[Xi], energy=y.v[Z]*y.v[Y];
        const Data a(y.v);
        y.v[Flux]=y.v[Heat]=y.v[Work]=0.;
        advance(closing);
        const Data d(y.v);
        check(std::abs(y.v[Heat]-y.v[Work]-d.z*y.v[Y]+energy)<1e-10);
        return {turn,turn_u,at_turn,floor_age,at_open,cap_age,
                y.v[Flux]/(closing-opening),d.density(y.v),y.v[Y],
                y.v[Heat],y.v[Work],xi1,y.v[Xi],a.cap()*a.x/a.z};
    }
};

struct Pair {
    Trial l,r;
    double upper;
    bool operator<(const Pair& other) const {return upper<other.upper;}
};
struct Result {Trial best,ref;double upper;int splits;};
Result optimize(const Window& w,double tol) {
    std::priority_queue<Pair> q;
    Trial ref=w.trial(w.age), best=ref;
    auto add=[&](Trial l,Trial r) {
        if(l.mean>best.mean) best=l;
        if(r.mean>best.mean) best=r;
        double m1=l.xi1-r.xi1,m2=l.xi2-r.xi2;
        check(m1>-1e-11 && m2>=m1-1e-11);
        // Two bounds. See search.md for the continuous inequalities.
        double upper=std::min(l.mean*std::exp(2.54*std::max(0.,m2)),
                              r.mean+r.price*std::max(0.,m2-m1)/(closing-opening));
        check(upper>=std::max(l.mean,r.mean)-2e-14);
        q.push({l,r,upper});
    };
    add(ref,w.trial(opening));
    int count=0;
    while(q.top().upper-best.mean>tol*w.base) {
        Pair top=q.top(); q.pop();
        Trial c=w.trial((top.l.turn+top.r.turn)/2);
        check(c.mean<=top.upper+2e-14);
        add(top.l,c);add(c,top.r);
        check(++count<100000);
    }
    // Refine a witness only. The upper estimate does not depend on this step.
    double a=std::max(w.age,best.turn-.005),b=std::min(opening,best.turn+.005);
    for(int i=0;i<30;++i) {
        Trial l=w.trial(a+(b-a)/3), r=w.trial(b-(b-a)/3);
        if(l.mean>best.mean) best=l;
        if(r.mean>best.mean) best=r;
        if(l.mean<r.mean) a=l.turn; else b=r.turn;
    }
    check(q.top().upper>=best.mean-2e-14);
    return {best,ref,q.top().upper,count};
}

void show(double P,int n,double tol) {
    Window w(P,n);
    Result sol=optimize(w,tol);
    Trial t=sol.best,b=sol.ref;
    std::cout<<P<<','<<t.turn<<','<<t.turn_u<<','<<t.at_turn<<',';
    if(t.floor_age>=0) std::cout<<t.floor_age;
    std::cout<<','<<t.at_open<<',';
    if(t.cap_age>=0) std::cout<<t.cap_age;
    std::cout<<','<<t.mean<<','<<t.mean/b.mean<<','<<t.density/b.density<<','
             <<t.yield/b.yield<<','<<t.heat<<','<<t.work<<','<<sol.upper/b.mean
             <<','<<sol.splits<<'\n';
}
} // namespace

int main(int argc,char** argv) {
    int n=argc>1?std::stoi(argv[1]):256;
    double tol=argc>2?std::stod(argv[2]):1.e-8;
    check(n>=64 && n<=4096 && tol>=1e-9 && tol<=.01);
    std::cout<<std::setprecision(15)
             <<"P,turn,turn_u,turn_fraction,floor_age,opening_fraction,cap_age,mean_flux,"
               "flux_ratio,density_ratio,yield_ratio,heat,work,upper_ratio,splits\n";
    std::vector<double> rates={.1783745417101,.2,.25,.5,.75,.85,1.,1.22039335213,1.25,1.5,1.57437641625,2.,4.};
    if(argc>3) rates={std::stod(argv[3])};
    for(double p:rates) {
        check(p>=.17837454171008 && p<=10.);
        show(p,n,tol);
    }
}
