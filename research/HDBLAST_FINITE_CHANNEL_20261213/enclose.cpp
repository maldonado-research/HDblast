// Outward-rounded enclosures for the shell with a reflecting internal channel.
// Build flags and input checks are in enclose.py. No fast math or contraction.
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
    double earliest=-1,peak=0;
    bool gate=false,after=false;
    struct Slice {I clock, speed;};
    vector<Slice> history;
    size_t pos[7]={};
    I delay,clock,slopeIntegral,arrival,clockAtTurn,energyAtTurn;
    double error=0;
    int R=0;
    bool arrived=false;
    // Certified snapshots at specified values of the channel clock.
    struct Sample {
        I target, energy, field, velocity;
        bool seen=false;
        explicit Sample(double s):target(s){}
        void add(I range,I e,I p,I v){
            if(range.r<target.l || range.l>target.r)return;
            energy=seen?hull(energy,e):e;
            field=seen?hull(field,p):p;
            velocity=seen?hull(velocity,v):v;
            seen=true;
        }
    };
    Sample samples[5]={Sample(.25),Sample(2),Sample(2.25),Sample(2.5),Sample(3.25)};
    I alpha(I L) const {return root(L0/L);}
    I rate(I L) const {return law.impedance/sq(alpha(L))/alpha(L);}
    // The lower clock endpoint advances monotonically for each lag.
    I delayed(I query,int k){
        if(query.r<0)return 0;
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
        int sign=1;
        for(int k=1;k<=6 && R;k++){
            sign*=-R;
            I shift=times-k*delay;
            if(shift.r<0)break;
            sum=sum+sign*delayed(shift,k);
        }
        return 2*law.impedance*sum;
    }
    I radii,speeds,fluids,positions,slopes;
    explicit Solver(Law law,double a,double H):law(law),v{1/sq(a),H,0,0,0},L0(v.L){}
    // The omitted quantum sector contributes bounded additive errors.
    State rhs(State w,I j,I mem) const {
        auto [L,H,p,u,r]=w;
        auto [V,S,Lip]=law.potential(p);
        I b=coupling(p),z=sq(u)/2+r;
        I drag=rate(L), echo=mem/sq(sq(alpha(L)))+sym(error);
        return {-2*L*H,-L-2*sq(H)+4*V+2*sq(V)-2*sq(z)-(1+V+z)*sq(u)
                -sq(j)-sq(j-b*u)+sym(4e-10),
                u,2*b*j-(3*H+drag+sq(b))*u-S-echo+sym(4e-9),
                drag*sq(u)+echo*u-4*H*r};
    }
    // Return true after a certified upward crossing or a rejection threshold.
    bool advance(I step,I j0,I j1,bool conformal=false){
        // Steps in s after the input avoid accumulated uncertainty in the
        // positions of sharp echoes. Convert each length back to proper time.
        I h=conformal?step*I(.93999,1):step;
        I ds=conformal?step:step/I(.93999,1);
        I times=clock+I(0,ds.r);
        check(times.r<9.58 && times.r<(7*delay).l,"echo count");
        I mem=memory(times);
        I j=hull(j0,j1),span(0,h.r);
        check(h.l>0 && (t+h).r<9 && j.size()<5,"step");
        // An enclosure of all derivatives on the bootstrap domain.
        State d{sym(.004),sym(1300),sym(.2),sym(6400),sym(2)};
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
        history.push_back({now,al*u});
        for(auto &q:samples)q.add(now,sq(sq(al))*r,p,u);
        auto [V,S,Lip]=law.potential(p);
        slopeIntegral=slopeIntegral+h*I(0,S.size());
        check(slopeIntegral.r<15.49,"integrated slope");
        check(L.l>0 && L.r<(L0/sq(I(94)/100)).l && H.l>-.03 &&
              u.size()<.2 && S.size()<17 && V.r+(sq(u)/2+r).r<.0199 &&
              p.l>-.000001 && p.r<1 && d.H.size()<1300 && d.u.size()<6400 && d.r.size()<2,"bootstrap");
        I b=coupling(p),b0=coupling(v.p),bc(b0.mid()),jm=(j0+j1)/2;
        I j2=(sq(j0)+j0*j1+sq(j1))/3;
        // Average the incident polynomial exactly. Bound the state variation
        // by integrating directional derivatives over the tube.
        I x=1000000*p;
        I db=-2000000*x*b*(I(1)/10/(sq(x)+I(1)/100)+1/(4761+sq(x)));
        I drag=rate(L);
        I echo=mem/sq(sq(al))+sym(error);
        I du=-3*u*d.H+3*H*drag*u+(2*db*(j-b*u)-Lip)*u-(3*H+drag+sq(b))*d.u;
        I a=3*v.H+rate(v.L)+sq(bc);
        I speed=(1-h*a)*v.u+h*(2*bc*jm+(b0-bc)*(2*jm-(b0+bc)*v.u)
                     -law.potential(v.p).S-echo+sym(4e-9))+sq(h)/2*du;
        I speed1=v.u+h*d.u;
        I z=sq(u)/2+r,bu=b*u;
        I hdot=-L-2*sq(H)+4*V+2*sq(V)-2*sq(z)-(1+V+z)*sq(u)
                       -2*j2+2*jm*bu-sq(bu)+sym(4e-10);
        // j and bu can be correlated within a step. Correct for that below.
        hdot=hdot+2*(j-jm)*(bu-bu.mid());
        I nextH=cut(v.H+h*hdot,v.H+h*d.H);
        I rad=cut(v.r+h*d.r,I(0,.1));
        State next{v.L+h*d.L,nextH,v.p+h*v.u+sq(h)/2*d.u,cut(speed,speed1),rad};

        if(after && !gate && next.p.l>=(D+W).r){
            check((t+h).r<.02999,"early shoulder entry");
            printf("gate %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   (t+h).r,nextH.l,nextH.r,next.p.l,next.p.r,next.u.l,next.u.r,next.r.r);
            gate=true;
        }
        peak=max(peak,p.r);
        if(!arrived && now.r>=delay.l){
            arrival=t;
            arrived=true;
        }
        if(arrived && clock.l<=delay.r)arrival=hull(arrival,t+span);
        if(earliest<0 && (H.r>=0 || nextH.r>=0)){
            earliest=t.l;clockAtTurn=now;energyAtTurn=sq(sq(al))*r;
            radii=root(L0/L);speeds=u;fluids=r;positions=p;slopes=d.H;
        }
        if(earliest>=0){
            check(d.H.l>0,"nontransverse or tube too wide");
            clockAtTurn=hull(clockAtTurn,now);
            energyAtTurn=hull(energyAtTurn,sq(sq(al))*r);
            radii=hull(radii,root(L0/L));speeds=hull(speeds,u);
            fluids=hull(fluids,r);positions=hull(positions,p);slopes=hull(slopes,d.H);
        }
        v=next;t=t+h;clock=clock+ds;
        auto report=[&](I x,I y){
            for(auto &q:samples){
                check(q.seen && x.l>q.target.r,"sample outside coverage");
                printf("snap%.0f %.17g %.17g %.17g %.17g %.17g %.17g\n",
                       q.target.l*100,q.energy.l,q.energy.r,q.field.l,q.field.r,
                       q.velocity.l,q.velocity.r);
            }
            check((arrived && x.l>delay.r)||(!arrived && x.r<delay.l),"echo order");
            printf("bounds %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                x.l,x.r,y.l,y.r,arrival.l,arrival.r,slopeIntegral.r);
        };
        if(nextH.l>0){
            check(earliest>=0 && gate,"upward crossing");
            report(clockAtTurn,energyAtTurn);
            printf("turn %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   earliest,t.r,radii.l,radii.r,speeds.l,speeds.r,fluids.l,fluids.r,positions.l,positions.r,slopes.l,slopes.r);
            return true;
        }
        if(nextH.r<0 && (I(.05120360)-.04525879*next.L/L0).r<(-.32001*nextH).l){
            check(earliest<0,"ambiguous");
            I margin=-.32001*nextH-(I(.05120360)-.04525879*next.L/L0);
            check(margin.l>0,"rejection margin");
            report(clock,sq(sq(alpha(next.L)))*next.r);
            printf("blocked %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",
                   t.l,t.r,nextH.l,nextH.r,next.p.l,next.p.r,peak,margin.l,next.u.r);
            return true;
        }
        return false;
    }
};
int main(int argc,char **argv){
    check(argc==11 && fegetround()==FE_TONEAREST,"arguments or rounding");
    int n=atoi(argv[1]),m=atoi(argv[2]),g=atoi(argv[3]),sub=atoi(argv[4]);
    auto read=[](){double x;check(fread(&x,sizeof(x),1,stdin)==1 && isfinite(x),"input");return x;};
    double a=read(),H=read(),t=read(),j=read();
    check(t==0 && j==0 && sub>=1 && n>0,"contact");
    check(0<m && atoi(argv[5])<=125 && 0<=g && atoi(argv[6])<=2000, "parameters");
    Solver s({I(m,atoi(argv[5]))/1000,I(g,atoi(argv[6]))/1000,root(2*P)},a,H);
    s.R=atoi(argv[7]);
    s.delay=I(atoi(argv[8]))/1000;
    s.error=atoi(argv[9])?1.000001e-6:0;
    int refine=atoi(argv[10]);
    check(abs(s.R)<=1 && s.delay.l>1.4999 && s.delay.r<10.0001 && refine>=1,"channel");
    check(0<m && m<=atoi(argv[5]) && g<=atoi(argv[6]),"parameter order");
    try{
        for(int i=0;i<n;i++){
            double tn=read(),jn=read();
            auto point=[&](int k){return (I(sub-k)*j+k*I(jn))/sub;};
            for(int l=0;l<sub;l++)
                check(!s.advance((I(tn)-t)/sub,point(l),point(l+1)),"early exit");
            t=tn;j=jn;
        }
        check(s.earliest<0 && s.peak<D.l && s.v.u.l>0,"input interval");
        printf("end %.17g %.17g %.17g %.17g\n",s.t.r,s.v.H.r,s.v.p.l,s.v.p.r);
        s.after=true;
        for(;;){
            double dt=s.clock.l<.025?0x1p-20:0x1p-12;
            if(s.R)for(int k=1;k<=6;k++){
                I q=s.clock-k*s.delay;
                if(q.r>=-.0003 && q.l<.026)dt=0x1p-20;
            }
            if(s.advance(dt/refine,0,0,true))break;
        }
    }catch(const exception &e){
        fprintf(stderr,"%s at %.9g H=[%.10g,%.10g] p=[%.10g,%.10g] u=[%.10g,%.10g] r=[%.10g,%.10g]\n",
          e.what(),s.t.r,s.v.H.l,s.v.H.r,s.v.p.l,s.v.p.r,s.v.u.l,s.v.u.r,s.v.r.l,s.v.r.r);
        return 1;
    }
}
