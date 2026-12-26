// Validated second-order enclosures for the fixed-power pulse in bounds.md.
// IEEE binary64, round to nearest, no contraction or fast-math.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#ifdef __FAST_MATH__
#error "Fast-math invalidates directed enclosures"
#endif

namespace {
void require(bool ok) {
    if(!ok) throw std::runtime_error("Interval check failed");
}
double down(double x){return std::nextafter(x,-INFINITY);}
double up(double x){return std::nextafter(x,INFINITY);}
struct I {
    double lo,hi;
    I(double x=0.):lo(x),hi(x){}
    I(double a,double b):lo(a),hi(b){require(a<=b);}
};
I operator+(I a,I b){return {down(a.lo+b.lo),up(a.hi+b.hi)};}
I operator-(I a){return {-a.hi,-a.lo};}
I operator-(I a,I b){return a+(-b);}
I operator*(I a,I b){
    auto x=std::minmax({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return {down(x.first),up(x.second)};
}
I inv(I a){require(a.lo>0);return {down(1/a.hi),up(1/a.lo)};}
I operator/(I a,I b){return a*inv(b);}
I root(I a){
    require(a.lo>0);
    return {down(std::sqrt(a.lo)),up(std::sqrt(a.hi))};
}
std::ostream& operator<<(std::ostream& o,I a){return o<<"["<<a.lo<<", "<<a.hi<<"]";}
I pad(double x){return {-x,x};}
I decimal(double x){return {down(x),up(x)};}
template<class T> T sq(T x){return x*x;}
template<class T> T fourth(T x){return sq(sq(x));}
I exponential(I x){
    require(x.lo>=-0.001 && x.hi<=2);
    I v(1.);
    for(int k=26;k>=1;--k) v=1+x*v/k;
    return v+pad(1e-17);
}
I sine(I x,bool cosine){
    require(x.lo>=-1.6 && x.hi<=1.6);
    I v(1.);
    for(int k=cosine?24:25;k>=2;k-=2) v=1-sq(x)*v/(k*(k-1));
    return (cosine?v:x*v)+pad(1e-18);
}

// Value and total derivative with respect to the emission label.
struct D {
    I v,d;
    explicit D(I a):v(a),d(0.){}
    D(I a,I b):v(a),d(b){}
    explicit D(double a=0.):v(a),d(0.){}
};
D operator+(D a,D b){return {a.v+b.v,a.d+b.d};}
D operator-(D a,D b){return {a.v-b.v,a.d-b.d};}
D operator*(D a,D b){return {a.v*b.v,a.v*b.d+a.d*b.v};}
D operator/(D a,D b){
    I v=a.v/b.v;
    return {v,(a.d-v*b.d)/b.v};
}
D root(D a){I r=root(a.v);return {r,a.d/(2*r)};}
D operator*(I a,D b){return D(a)*b;}
D operator*(double a,D b){return D(a)*b;}
D operator-(double a,D b){return D(a)-b;}
D operator+(double a,D b){return D(a)+b;}
D operator/(double a,D b){return D(a)/b;}
D operator/(D a,double b){return a/D(b);}
D operator*(D a,double b){return a*D(b);}

const I e=I(9)/5, A=root(1+sq(e)), g=3*A/e-e/A;
const I sigma0=(A-root(sq(A)-8/sq(e)))/(2*e), pi=decimal(3.141592653589793);
const I t1=decimal(3.671418026706), t2=t1+1;
struct Source {
    D b,J,m,L,Ls;
    bool tilted;
    Source(I s,I amp,int band){
        I S=g/(8+(g/sigma0-8)*exponential(g*s));
        D sigma(S,-S*(g-8*S));
        J=sigma*(D(g)-8*sigma);
        b=D(A)-2*e*sigma;
        m=sq(e)*(D(sq(A))-sq(b));
        tilted=band>0 && band<4 && amp.hi>0;
        if(!tilted) return;
        D C(1-amp), Cp(0.);
        if(band!=2){
            I k=band==1 ? pi*I(1000)/160 : -pi*I(1000)/124;
            I x=k*(s-I(band==1?520:697)/1000);
            I sn=sine(x,false),cs=sine(x,true);
            D a(sn,k*cs), w(cs,-k*sn);
            C=1-amp*fourth(a);
            Cp=(-4*amp*k)*(sq(a)*a*w);
        }
        L=sq(e)*(1-sq(C))/sq(b);
        D ms=(-4*sq(e)*e)*b*J;
        Ls=(L*ms/D(sq(e))-2*sq(e)*C*Cp)/sq(b);
    }
};

// Integrals of x^p (1−L F)^−3/2 from z to 1/e, for p=0,4.
// Integrate five polynomial terms, bound tails in value and derivative.
D lapse(D z,const Source& a){
    if(!a.tilted) return 1/a.b;
    D L=a.L, m=a.m;
    require(m.v.lo>0 && m.v.hi<8 && z.v.lo>0 && z.v.hi<.5);
    I f(0.,1.31), x4(0.,.096);
    I ratio=L.v*f;
    double r=std::max(-ratio.lo,ratio.hi);
    require(r<.03);
    I r5=fourth(I(r))*r;
    // For n>=5, a_n <= n+1. Sum a_n r^n <= 7 r^5,
    // sum n a_n r^(n-1) <= 34 r^4 for 0<=r<=.03.
    I tail=7*r5;
    I tail_d=34*fourth(I(r))*(L.d*f-L.v*x4*m.d);
    I end_error=tail*pad(1.)*z.d;
    I diff=pad(1.)*tail_d+end_error;
    D rem(tail*pad(1.),diff);
    std::array<D,11> M;
    D high(inv(e)),low=z;
    for(int j=0;j<=10;++j){
        M[j]=(high-low)/(2*j+1);
        high=high/D(sq(e)); low=low*sq(z);
    }
    D g0=M[0]+rem,g4=M[2]+rem,p(1.);
    for(int k=1;k<=4;++k){
        p=p*L*(2*k+1)/(2*k);
        for(int j=0;j<=10-2*k;++j)
            M[j]=M[j]+M[j+1]-m*M[j+2];
        g0=g0+p*M[0];g4=g4+p*M[2];
    }
    return 1/a.b+(a.Ls*g0+4*sq(e)*e*a.b*a.J*sq(a.L)*g4)/2;
}

struct Rates {
    D z,Y,t,Q;
    Rates(D x,D y,const Source& a){
        D S=1.125+y*fourth(x), F=1+sq(x)-a.m*fourth(x);
        D h=root(sq(S)-F),c=root(1-a.L*F),B=lapse(x,a);
        D scale=B*F/(S-h/c);
        z=D(0.)-h*scale;
        Y=2*sq(e)*e*a.b*a.J*(S-h*c)/F;
        t=scale/x;
        Q=fourth(x)*Y;
        require(z.v.hi<0 && Y.v.lo>0 && t.v.lo>0 && B.v.lo>0);
    }
};

I clip(I x,I h){
    return {std::clamp(x.lo,0.,h.lo),std::clamp(x.hi,0.,h.hi)};
}
struct Result {I flux,density,early,heat,energy;};
Result run(I amp,int n){
    I density,early,heat,energy;
    bool closed=false;
    I z(.40539201703575,.40539201703577),Y(0.),t(0.),flux(0.);
    I h=inv(I(n));
    require(n%1000==0);
    for(int i=0;i<72*n/100 && t.lo<t2.hi;++i){
        int band=0;
        for(int cut:{520,600,635,697}) if(i>=cut*(n/1000)) ++band;
        I s=I(i)/n;
        Rates start(D(z),D(Y),Source(s,amp,band));
        // Rectangular tube for the whole step. Inward speeds at the
        // initial faces, strict margins on the opposite faces.
        I X((z-4*h).lo,z.hi),U(Y.lo,(Y+12*h).hi);
        Source src(I(s.lo,(s+h).hi),amp,band);
        Rates v(D(X),D(U),src);
        require(v.z.v.lo> -4 && v.Y.v.hi<12);
        Rates a(D(X,v.z.v),D(U,v.Y.v),src);
        auto inc=[&](D slope,D deriv){
            return h*(slope.v+h*deriv.d/2);
        };
        I next=t+inc(start.t,a.t);
        auto add_window=[&](I& integral,I left,I right){
            if(next.hi<left.lo || t.lo>right.hi) return;
            if(t.lo>=left.hi && next.hi<=right.lo){
                integral=integral+inc(start.Q,a.Q);
            } else {
                I before=clip((left-t)/v.t.v,h),until=clip((right-t)/v.t.v,h);
                I dt=until-before;
                integral=integral+I(std::max(0.,dt.lo),dt.hi)*v.Q.v;
            }
        };
        add_window(early,t1-1,t1);
        add_window(flux,t1,t2);
        if(next.hi<t2.lo){
            heat=heat+inc(D(z)*start.Y,D(X,v.z.v)*a.Y);
        } else if(t.lo<=t2.hi){
            heat=heat+clip((t2-t)/v.t.v,h)*X*v.Y.v;
        }
        if(next.hi>=t2.lo && t.lo<=t2.hi){
            I dt=clip((t2-t)/v.t.v,h);
            I Z=z+dt*v.z.v, G=Y+dt*v.Y.v;
            I at=fourth(Z)*G, E=Z*G;
            if(!closed) energy=E;
            else energy=I(std::min(energy.lo,E.lo),std::max(energy.hi,E.hi));
            if(!closed) density=at;
            else density=I(std::min(density.lo,at.lo),std::max(density.hi,at.hi));
            closed=true;
        }
        z=z+inc(start.z,a.z);
        Y=Y+inc(start.Y,a.Y);
        t=next;
    }
    require(t.lo>t2.hi);
    require(closed);
    return {flux,density,early,heat,energy};
}
}

int main(){
    static_assert(std::numeric_limits<double>::is_iec559);
    require(std::fegetround()==FE_TONEAREST);
    constexpr int n=160000;
    require(n>=1000 && n<=200000);
    Result ref=run(I(0),n);
    std::cout<<std::setprecision(13)<<"Reference "<<ref.flux<<" "<<ref.density<<std::endl;
    require(ref.flux.lo>8.39787e-7 && ref.flux.hi<8.39790e-7);
    require(ref.density.lo>3.33926e-6 && ref.density.hi<3.33927e-6);
    for(double d:{.0027877,.0027881,.01}){
        Result trial=run(decimal(d),n);
        I ratio=trial.flux/ref.flux;
        if(d==.0027877) require(ratio.lo>1.056818 && ratio.hi<1.056822);
        if(d==.0027881) require(ratio.lo>1.056827 && ratio.hi<1.056831);
        if(d==.01) require(ratio.lo>1.24009 && ratio.hi<1.240095);
        std::cout<<"Peak deficit "<<d<<" ratio "<<ratio<<" density "<<trial.density/ref.density<<std::endl;
    }
    Result band=run(I(down(.0027877),up(.0027881)),n);
    I density=band.density/ref.density, early=band.early/ref.early;
    require(density.lo>1.000236 && density.hi<1.000317);
    require(early.lo>.97110 && early.hi<.97112);
    I heat=band.heat/ref.heat, energy=band.energy/ref.energy;
    I work=(band.heat-band.energy)/(ref.heat-ref.energy);
    require(heat.lo>.999455 && heat.hi<.999457);
    require(energy.lo>1.000266 && energy.hi<1.000288);
    require(work.lo>.999269 && work.hi<.999275);
    std::cout<<"Cumulative heat "<<heat<<" energy "<<energy<<" work "<<work<<std::endl;
    std::cout<<"Previous exposure "<<early<<std::endl;
    std::cout<<"Band "<<band.flux/ref.flux<<" density "<<band.density/ref.density<<std::endl;
}
