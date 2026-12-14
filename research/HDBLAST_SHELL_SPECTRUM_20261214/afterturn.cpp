// Interval continuation of the reduced two-channel shell through recollapse.
// Adapted from HDBLAST_FINITE_CHANNEL_20261213/enclose.cpp (same repository).
// Compile with afterturn.py. See afterturn.md for hypotheses and checks.
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>
#include <stdexcept>
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
void check(bool ok, const char *why){ if(!ok) throw runtime_error(why); }
const double inf=numeric_limits<double>::infinity();
double down(double v){return nextafter(v,-inf);}
double up(double v){return nextafter(v,inf);}
struct I {
    double l,r;
    I(double a=0):l(a),r(a){}
    I(double a,double b):l(a),r(b){check(a<=b,"empty interval");}
    double mid() const{return (l+r)*.5;}
    double size() const{return max(abs(l),abs(r));}
};
I hull(I a,I b){return {min(a.l,b.l),max(a.r,b.r)};}
I cut(I a,I b){return {max(a.l,b.l),min(a.r,b.r)};}
I sym(double a){return {-a,a};}
I operator+(I a,I b){return {down(a.l+b.l),up(a.r+b.r)};}
I operator-(I a,I b){return {down(a.l-b.r),up(a.r-b.l)};}
I operator-(I a){return {-a.r,-a.l};}
I operator*(I a,I b){
    double x=a.l*b.l,y=a.l*b.r,z=a.r*b.l,w=a.r*b.r;
    return {down(min(min(x,y),min(z,w))),up(max(max(x,y),max(z,w)))};
}
I operator/(I a,I b){
    check(b.l>0,"division"); return a*I(down(1/b.r),up(1/b.l));
}
I sq(I a){
    double x=a.l*a.l,y=a.r*a.r;
    return {a.l<=0 && a.r>=0?0:down(min(x,y)),up(max(x,y))};
}
I root(I a){
    double l=down(down(sqrt(a.l))),r=up(up(sqrt(a.r)));
    check(l>0 && sq(l).r<=a.l && sq(r).l>=a.r,"root");
    return {l,r};
}
I tenth(I a){I x=sq(sq(a))*a;return sq(x);}
I coupling(I phi){
    I z=sq(1000000*phi),w=z+I(1)/100;
    double l=pow(w.r,-.1)*(1-1e-12),r=pow(w.l,-.1)*(1+1e-12);
    check(0<l && (tenth(l)*w).r<=1 && (tenth(r)*w).l>=1,"tenth root");
    return 95*I(l,r)/(1+z/4761);
}
const I P=I(1272)/100000, D=I(12)/10000, W=I(3)/100000;
struct Law {
    I m, impedance, amp;
    // The second component is dV/dphi. The third is a slope bound for dV/dphi.
    struct Jet {I V,S,L;};
    Jet potential(I p) const {
        Jet j;
        bool seen=false;
        auto add=[&](I v,I s,I l){
            if(!seen){ j={v,s,l};seen=true; }
            else j={hull(j.V,v),hull(j.S,s),hull(j.L,l)};
        };
        if(p.l<=D.r){
            I x=I(p.l,min(p.r,D.r))/D;
            add(P*sq(x)*(3-2*x),6*P/D*x*(1-x),6*P/sq(D)*(1-2*x));
        }
        if(p.r>=D.l){
            I q=p-D;
            if(q.l<=W.r){
                I x=cut(q/W,{0,1}),f=sq(x)*(3-2*x);
                I a=amp-m*W*sq(x)*x*(1-x/2);
                add(sq(a)/2,-m*f*a,sq(m*f)-m*a*6*x*(1-x)/W);
            }
            if(q.r>=W.l){
                I a=amp-m*(q-W/2);
                add(sq(a)/2,-m*a,sq(m));
            }
        }
        check(seen,"branch");
        return j;
    }
};
struct State {I L,H,p,u,r;}; // inverse squared radius, expansion, scalar, speed, radiation
State box(State v,State d,I h){
    return {v.L+h*d.L,v.H+h*d.H,v.p+h*d.p,v.u+h*d.u,v.r+h*d.r};
}
struct Solver {
    Law law;
    State v;
    I t, L0;
    I R, delay=2, clock;
    struct Slice {I clock, speed;};
    vector<Slice> history;
    size_t pos[13]={};
    double lower[13]={};
    I logGrowth, topSpeed;
    struct Range {
        I t;
        bool seen=false;
        void include(I time){
            t=seen?hull(t,time):time;
            seen=true;
        }
    };
    Range rise, fall;
    I alpha(I L) const {return root(L0/L);}
    I rate(I L) const {return law.impedance/sq(alpha(L))/alpha(L);}
    // The lower clock endpoint advances monotonically for each lag.
    I delayed(I query,int k){
        if(query.r<0)return 0;
        if(pos[k])check(query.l>=lower[k],"delayed range went backwards");
        lower[k]=query.l;
        check(!history.empty() && query.r<=history.back().clock.r,"future echo");
        size_t &i=pos[k];
        while(i<history.size() && history[i].clock.r<query.l)i++;
        check(i<history.size() && history[i].clock.l<=query.r,"missing echo");
        I y=history[i].speed;
        for(size_t j=i+1;j<history.size() && history[j].clock.l<=query.r;j++)
            y=hull(y,history[j].speed);
        if(query.l<=0)y=hull(y,0);
        return y;
    }
    I memory(I times){
        I sum;
        I sign(1);
        for(int k=1;k<=12;k++){
            sign=sign*(-R);
            I shift=times-k*delay;
            if(shift.r<0)break;
            sum=sum+sign*delayed(shift,k);
        }
        return 2*law.impedance*sum;
    }
    explicit Solver(Law law,double a,double H):law(law),v{1/sq(a),H,0,0,0},L0(v.L){}
    State rhs(State w,I j,I mem) const {
        auto [L,H,p,u,r]=w;
        auto [V,S,Lip]=law.potential(p);
        I b=coupling(p),z=sq(u)/2+r;
        I drag=rate(L), echo=mem/sq(sq(alpha(L)));
        return {-2*L*H,-L-2*sq(H)+4*V+2*sq(V)-2*sq(z)-(1+V+z)*sq(u)
                -sq(j)-sq(j-b*u),
                u,2*b*j-(3*H+drag+sq(b))*u-S-echo,
                drag*sq(u)+echo*u-4*H*r};
    }
    // Stop once a positive lower bound for M/a^2 exceeds unity in contraction.
    bool advance(I step,I j0,I j1,bool conformal=false){
        // Steps in s after the input avoid accumulated uncertainty in the
        // positions of sharp echoes. Convert each length back to proper time.
        I h=conformal?step*I(.43999,1.01):step;
        I ds=conformal?step:step/I(.43999,1.01);
        I times=clock+I(0,ds.r);
        check(times.r<25.999 && times.r<(13*delay).l,"echo count");
        I mem=memory(times);
        I j=hull(j0,j1),span(0,h.r);
        check(h.l>0 && (t+h).r<25.9 && j.size()<5,"step");
        // An enclosure of all derivatives on the bootstrap domain.
        State d{sym(.4),sym(1300),sym(.2),sym(6400),sym(8)};
        State w=box(v,d,span);
        w.u=cut(w.u,sym(.2));
        for(int i=0;i<3;i++){
            d=rhs(w,j,mem);
            State inner=box(v,d,span);
            inner.u=cut(inner.u,sym(.2));
            w={cut(w.L,inner.L),cut(w.H,inner.H),cut(w.p,inner.p),
               cut(w.u,inner.u),cut(w.r,inner.r)};
        }
        d=rhs(w,j,mem);
        auto [L,H,p,u,r]=w;
        I al=alpha(L);
        if(conformal) h=cut(h,step*al);
        else ds=cut(ds,step/al);
        I now=clock+I(0,ds.r);
        if(!history.empty())check(now.l>=history.back().clock.l,"history out of order");
        history.push_back({now,al*u});
        auto [V,S,Lip]=law.potential(p);
        check(L.l>0 && L.r<(L0/sq(I(44)/100)).l && al.r<1.01 && H.size()<.7 &&
              u.size()<.2 && S.size()<17 && (V+sq(u)/2+r).r<.12 &&
              p.l>-.000001 && p.r<1 && d.L.size()<.4 &&
              d.H.size()<1300 && d.u.size()<6400 && d.r.size()<8,"bootstrap");
        I b=coupling(p),b0=coupling(v.p),bc(b0.mid()),jm=(j0+j1)/2;
        I j2=(sq(j0)+j0*j1+sq(j1))/3;
        // Average the incident polynomial exactly. Bound the state variation
        // by integrating directional derivatives over the tube.
        I x=1000000*p;
        I db=-2000000*x*b*(I(1)/10/(sq(x)+I(1)/100)+1/(4761+sq(x)));
        I drag=rate(L);
        I echo=mem/sq(sq(al));
        I du=-3*u*d.H+3*H*drag*u+(2*db*(j-b*u)-Lip)*u-(3*H+drag+sq(b))*d.u;
        I a=3*v.H+rate(v.L)+sq(bc);
        I speed=(1-h*a)*v.u+h*(2*bc*jm+(b0-bc)*(2*jm-(b0+bc)*v.u)
                     -law.potential(v.p).S-echo)+sq(h)/2*du;
        I speed1=v.u+h*d.u;
        I z=sq(u)/2+r,bu=b*u;
        I hdot=-L-2*sq(H)+4*V+2*sq(V)-2*sq(z)-(1+V+z)*sq(u)
                       -2*j2+2*jm*bu-sq(bu);
        // j and bu can be correlated within a step. Correct for that below.
        hdot=hdot+2*(j-jm)*(bu-bu.mid());
        I nextH=cut(v.H+h*hdot,v.H+h*d.H);
        I rad=cut(v.r+h*d.r,I(0,.125));
        State next{v.L+h*d.L,nextH,v.p+h*v.u+sq(h)/2*d.u,cut(speed,speed1),rad};

        // Every zero belongs to a strictly transverse tube of known sign.
        if(H.l<=0 && H.r>=0){
            check(conformal,"zero during input");
            if(d.H.l>0)rise.include(t+span);
            else{
                check(d.H.r<0,"nontransverse or unresolved");
                fall.include(t+span);
            }
        }
        I speedRange=H/root(L);
        topSpeed=I(max(topSpeed.l,speedRange.l),max(topSpeed.r,speedRange.r));
        if(H.r>0)logGrowth=logGrowth+h*I(max(0.,H.l),H.r);
        v=next;
        t=t+h;
        clock=clock+ds;
        return conformal && v.H.r<0 && (v.L*(I(47)/5)).l>(I(1001)/1000).r;
    }
};
int main(int argc,char **argv){
    check(argc==4 && fegetround()==FE_TONEAREST && down(0.)<0.,"arguments or rounding");
    const int n=atoi(argv[1]), amp=atoi(argv[2]), ref=atoi(argv[3]);
    auto read=[](){double x;check(fread(&x,sizeof(x),1,stdin)==1 && isfinite(x),"input");return x;};
    double a=read(),H=read(),t=read(),j=read();
    check(t==0 && j==0 && n>0 && a>4.699 && a<4.7 && H<0 &&
          (abs(amp)==300 || abs(amp)==125) && (ref==1 || ref==2), "contact or parameters");
    Solver s({I(8)/100,1,root(2*P)},a,H);
    s.R=I(amp)/1000;
    try{
        for(int i=0;i<n;i++){
            double tn=read(),jn=read();
            auto point=[&](int k){return (I(ref-k)*j+k*I(jn))/ref;};
            for(int l=0;l<ref;l++)
                check(!s.advance((I(tn)-t)/ref,point(l),point(l+1)),"early exit");
            t=tn;
            j=jn;
        }
        const I E=s.law.potential(s.v.p).V+sq(s.v.u)/2+s.v.r;
        const I M=(s.v.L+sq(s.v.H)-E*(2+E))/sq(s.v.L);
        check(s.v.H.r<0 && M.l>(I(47)/5).r,"mass or rate after input");
        for(;;){
            double dt=s.clock.l<.025?0x1p-20:0x1p-12;
            for(int k=1;k<=12;k++){
                I q=s.clock-k*s.delay;
                if(q.r>=-.0003 && q.l<.026)dt=0x1p-20;
            }
            if(s.advance(dt/ref,0,0,true))break;
        }
        if(s.rise.seen || s.fall.seen){
            check(s.rise.seen && s.fall.seen && s.rise.t.r<s.fall.t.l &&
                  s.topSpeed.l>0 && s.logGrowth.l>0,"unresolved turn");
        }else{
            check(s.topSpeed.r==0 && s.logGrowth.r==0,"spurious expansion");
        }
        for(I v:{s.rise.t,s.fall.t,s.topSpeed,s.logGrowth,s.t})
            printf("%.17g %.17g\n",v.l,v.r);
    }catch(const exception &e){
        fprintf(stderr,"%s at %.9g H=[%.10g,%.10g] p=[%.10g,%.10g] u=[%.10g,%.10g] r=[%.10g,%.10g]\n",
          e.what(),s.t.r,s.v.H.l,s.v.H.r,s.v.p.l,s.v.p.r,s.v.u.l,s.v.u.r,s.v.r.l,s.v.r.r);
        return 1;
    }
}
