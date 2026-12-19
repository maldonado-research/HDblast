// Joint pressure and entropy restrictions. Extends the source-pressure search. C++17.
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
enum Index {Sigma,Z,Y,Tau,Xi,Flux,Heat,Work,LogJ,Count};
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


// The entropy ratio c(rho) = 2 + log(q) log(1-q) / Li2(q).
// Invert the energy integral Li2(q)=rho*pi^2/6. Here 0<rho<0.8.
double energy(double q) {
    double power=q, sum=q;
    for(int i=2;i<1000;++i) {
        power*=q;
        double old=sum;
        sum+=power/(i*i);
        if(sum==old) return sum;
    }
    throw std::runtime_error("power series not converged");
}

double local(double rho) {
    constexpr double integral=1.6449340668482264365;
    check(rho>0. && rho<.8);
    double target=rho*integral, q=rho;
    for(int n=0;n<18;++n) {
        double error=target-energy(q);
        if(std::abs(error)<5e-15*target)
            return 2+std::log(q)*std::log1p(-q)/target;
        q=std::min(.95,q-error*q/std::log1p(-q));
    }
    throw std::runtime_error("power inversion");
}

enum Mode {Full, Down, Entropy, Up};
struct Arc {
    Mode mode;
    double u0,p0,P,scale;
    // Negative scale denotes the constant-c comparison.
    double allowance(const Data& d,double j) const {
        if(scale<0.) return -scale;
        double p=d.low+e*j/(3*d.b);
        return local(j/(scale*(d.s+p)/2));
    }
    double pressure(const Point& y,const Data& d) const {
        if(mode==Full) return d.s;
        if(mode==Down && std::isinf(P)) return p0;
        if(mode==Entropy) return d.low+e*std::exp(y.v[LogJ])/(3*d.b);
        return p0+(mode==Up?P:-P)*(y.u-u0);
    }
    double margin(const Point& y) const {
        const Data d(y.v);
        if(mode==Down) {
            const double j=3*d.b*(pressure(y,d)-d.low)/e;
            if(j<=0.) return -P;
            return (2*allowance(d,j)-1)*j-P;
        }
        if(mode==Up) return d.s-pressure(y,d);
        return 1.;
    }
    State rhs(const Point& y) const {
        const Data d(y.v);
        const double p=pressure(y,d);
        const double j=mode==Entropy?std::exp(y.v[LogJ]):3*d.b*(p-d.low)/e;
        const double N=d.x/(d.z*d.b), gain=2*e*e*e*d.b*j/d.x;
        const double slope=mode==Entropy?
            -(g-16*d.s+6*(d.s-p)+6*d.b*(allowance(d,j)-1)/e):0.;
        return {-j,-d.H*d.x/d.b,gain,N,2*d.x*gain/d.L,
                d.z*d.z*d.z*d.z*gain,d.z*gain,d.H*N*d.z*y.v[Y],slope};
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
    double turn,turn_u,at_turn,change,at_open,cap_age;
    double mean,density,yield,heat,work,xi1,xi2,price;
};

struct Window {
    Point seed;

    struct Start {Point state; Arc segment;};
    std::vector<Start> path;
    double P,du,age,base,scale,change=-1.;
    double increment(const Point& y) const {
        Data d(y.v);
        return std::min(du,12*du*d.z*d.b/d.x);
    }
    static void validate(const Point& y, const Arc& arc) {
        const Data d(y.v);
        double p=arc.pressure(y,d);
        check(y.v[Z]>0 && p>=d.low-1e-12 && p<=d.s+1e-12);
    }
    Window(double limit,double K,int resolution):P(limit),du(1./resolution) {
        seed={0.,{(A-std::sqrt(A*A-8/(e*e)))/(2*e),.40539201703575862}};
        Arc arc{Full,0,0,0,0};
        while(seed.u<launch) seed=step(seed,arc,std::min(launch-seed.u,1./512));
        age=seed.v[Tau];
        Data d(seed.v);
        check(std::abs(age-2.2377428738681)<2e-11 && P>=d.s*(g-8*d.s)-2e-14);
        scale=K>0.?K*(g-8*d.s):K;
        // All turns share the entire descent up to their own turn.
        Point y=seed;
        arc={Down,seed.u,d.s,P,scale};
        while(true) {
            if(arc.mode==Down && arc.margin(y)<=1e-13) {
                Data now(y.v);
                double j=3*now.b*(arc.pressure(y,now)-now.low)/e;
                check(j>0.);
                y.v[LogJ]=std::log(j);
                arc.mode=Entropy;
                change=y.v[Tau];
            }
            validate(y,arc);
            path.push_back({y,arc});
            if(y.v[Tau]>=opening) break;
            double h=increment(y);
            Point end=step(y,arc,h);
            auto gap=[&](const Point& v){return arc.margin(v);};
            if(gap(end)<=0.) end=root(y,arc,h,gap);
            check(end.u>y.u);
            y=end;
        }
        base=trial(age).mean;
        check(std::abs(base/8.39788543331e-7-1)<5e-8);
    }

    Trial trial(double turn) const {
        check(turn>=age && turn<=opening);
        auto it=std::upper_bound(path.begin(),path.end(),turn,
            [](double t,const Start& v){return t<v.state.v[Tau];});
        --it;
        Point y=it->state;
        Arc arc=it->segment;
        if(y.v[Tau]<turn)
            y=root(y,arc,increment(y),[&](const Point& v){return turn-v.v[Tau];});
        validate(y,arc);
        double cap_age=-1.;
        auto advance=[&](double target) {
            while(y.v[Tau]+1e-14<target) {
                double h=increment(y);
                auto time=[&](const Point& v){return target-v.v[Tau];};
                auto gap=[&](const Point& v){return arc.margin(v);};
                Point end=step(y,arc,h);
                if(time(end)<=0) end=root(y,arc,h,time);
                if(gap(end)<=0) {
                    end=root(y,arc,end.u-y.u,gap);
                    check(arc.mode==Up);
                    arc.mode=Full;
                    cap_age=end.v[Tau];
                }
                check(end.u>=y.u);
                y=end;
                validate(y,arc);
            }
            check(std::abs(y.v[Tau]-target)<1e-11);
        };
        auto fraction=[&]() {
            const Data d(y.v);
            double v=(arc.pressure(y,d)-d.low)/(d.s-d.low);
            return std::clamp(v,0.,1.);
        };
        double turn_u=y.u, at_turn=fraction();
        if(turn==age || std::isinf(P)) {arc.mode=Full; cap_age=turn;}
        else arc={Up,y.u,arc.pressure(y,Data(y.v)),P,scale};
        advance(opening);
        const double at_open=fraction(), xi1=y.v[Xi], energy=y.v[Z]*y.v[Y];
        const Data a(y.v);
        y.v[Flux]=y.v[Heat]=y.v[Work]=0.;
        advance(closing);
        const Data d(y.v);
        check(std::abs(y.v[Heat]-y.v[Work]-d.z*y.v[Y]+energy)<1e-10);
        return {turn,turn_u,at_turn,(change<=turn?change:-1.),at_open,cap_age,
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

void show(double P,double K,int n,double tol) {
    Window w(P,K,n);
    Result sol;
    if(std::isinf(P)) {
        Trial t=w.trial(opening);
        sol={t,w.trial(w.age),t.mean,0};
    } else sol=optimize(w,tol);
    Trial t=sol.best,b=sol.ref;
    std::cout<<P<<','<<K<<','<<t.turn<<','<<t.turn_u<<','<<t.at_turn<<',';
    if(t.change>=0) std::cout<<t.change;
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
             <<"P,K,turn,turn_u,turn_fraction,entropy_age,opening_fraction,cap_age,mean_flux,"
               "flux_ratio,density_ratio,yield_ratio,heat,work,upper_ratio,splits\n";
    std::vector<double> rates={1.,1.5,2.,4.,10.};
    std::vector<double> scales={2.,4.,8.,16.,32.,64.,128.};
    if(argc>3) rates={std::stod(argv[3])};
    if(argc>4) scales={std::stod(argv[4])};
    for(double p:rates) for(double k:scales) {
        check(p>=.1783745417101 && (p<=100. || std::isinf(p)));
        check((k>=2. && k<=256.) || (k<=-1. && k>=-12.));
        show(p,k,n,tol);
    }
}
