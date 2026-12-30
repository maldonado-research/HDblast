// Radial emission and one gravitating cone of returns, adapted from HDBLAST_STREAMS.
// c++ -O3 -std=c++17 cone.cpp -o cone && ./cone launch.csv 0.5 0.8 4128
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled.
#endif

struct Input { double L,w,q; };
vector<Input> table;
Input load(int i,int steps) {
    int j=i*4128/steps;
    if(j==4128) return table.back();
    double z=double(i*4128%steps)/steps;
    auto a=table[j], b=table[j+1];
    return {(1-z)*a.L+z*b.L,(1-z)*a.w+z*b.w,(1-z)*a.q+z*b.q};
}
enum Var {s,y,Sigma,R,tau,rho,mInner,mOuter,kCheck,energy,wallWork,sourceWork,
          fresh,incident,returned,hit,storedQ,freshQ,emittedN,receivedN,impulse,loadR,hitNormal,nvar};
using State=array<double,nvar>;
struct Obs {
    double k,m,a,C,b,ms,out,back,j,P,Ps,returnQ,acc,chargeGap,inGap,rayError,spacing,v,theta,es,speed,C0,R0,dv,frontR,frontVelocity;
};
double cube(double x) {return x*x*x;}
double sq(double x) {return x*x;}
double refl,dt;
int steps;
double mlight(double r,double m){return 1+r*r-m/(r*r);}

struct Ray {
    double r,p,theta,ell,N,Q,C,R;
    double q() const {return sq(ell/(p*r));}
    double den() const {return N*p/sq(r);}
    double term() const {return N*p*(1+sq(r)+q());}
};
struct Rate {double r,p,theta;};
double startMu,endMu,wallW,rampStart,rampWidth;
Rate rhs(const Ray& g,double a,double m){
    double x=g.r,q=g.q();
    return {.5*a*(q-mlight(x,m)),a*g.p*(x+m/cube(x)-q/x),a*g.ell/(g.p*x*x)};
}
State eval(const State &z, vector<Ray> &rays, vector<Rate> &rate, int i,int first,Obs &o) {
    auto in=load(i,steps);
    double mu=startMu+(endMu-startMu)*clamp((i*dt-rampStart)/rampWidth,0.,1.);
    double st=sqrt(1-mu*mu);
    double S=z[s],Y=z[y],E=z[Sigma],T=z[R],sig=1.125+z[rho];
    double A=sqrt(1+S*S+Y*Y), b=A-2*S*E, pe=in.w*E;
    double ms=S*S*(A*A-b*b), a=1/(b+Y), am=a*ms;
    assert(S>0 && S<T && E>0 && b>abs(Y) && ms>0 && z[rho]>=0);
    int lo=first;
    while(lo+1<i && rays[lo+1].r<=S) ++lo;
    bool crossed=lo<i && rays[lo].r<=S;
    double dv=0,back=0,qr=0,frac=0,v=-1,es=0,speed=0,X=b+Y;
    Ray left=rays[lo];
    if(crossed){
        assert(lo+3<i);
        auto &g=rays[lo+1];
        frac=(S-left.r)/(g.r-left.r);
        assert(frac>=0 && frac<=1);
        auto mix=[&](double x,double y){return x+frac*(y-x);};
        left={S,mix(left.p,g.p),mix(left.theta,g.theta),mix(left.ell,g.ell),
                mix(left.N,g.N),mix(left.Q,g.Q),mix(left.C,g.C),mix(left.R,g.R)};
        v=dt*(lo+frac);
        // Derivative from the first three active rays.
        double d1=rays[lo+2].r-g.r,d2=rays[lo+3].r-rays[lo+2].r;
        double D=(d1+(frac-1.5)*(d2-d1))/dt;
        double q=left.q();
        dv=.5*a*(X*X-q)/D;
        es=left.p*(X*X+q)/(2*X);
        speed=(X*X-q)/(X*X+q);
        assert(D>0 && dv>0 && speed>0 && speed<=1);
        back=dv*left.N*es;
        qr=dv*left.Q;
    }
    double out=in.L+back;
    double Ps=(in.L+(1+speed)*back)/cube(S);
    double sourceAcc=A*((3*b*pe/S-Ps)/E-2*E)-S;
    double tagAngle=left.theta,tagC=left.C,tagR=left.R,hitN=left.N*dv;
    double gapN=0,qgap=0,minD=1e9,maxerr=0;
    double k=0,C=0,m=ms,Xr=0;
    auto boundary=[&](double aa,double mm){
        k=sqrt(sig*sig-1-1/sq(T)+mm/sq(sq(T)));
        Xr=T*(sig+k);
        C=aa*Xr;
        assert(k>0 && C>0);
    };
    boundary(a,ms);
    auto launch=[&](){return Ray{T,(1+mu)/Xr,0,T*st,refl*out/C,refl*(in.q+qr),C,T};};
    if(i==0) {
        rays[0]=launch();
        left=rays[0];
        rate[0]=rhs(left,a,m);
        minD=C*Xr*mu/(1+mu);
    } else {
        // Extend the bracketing trajectory only for crossing interpolation.
        for(int n=first;n<=lo;n++)rate[n]=rhs(rays[n],a,ms);
    }
    double frontR=left.r,frontVelocity=rhs(left,a,ms).r;
    for(int n=lo+1;n<=i;n++){
        double du=(n==lo+1 ? (1-frac)*dt:dt);
        auto &pt=rays[n];
        double l0=left.den(),t0=left.term(),aa=0,ma=0;
        // Last constraint trapezoid depends on this step's receiver clock.
        for(int trial=0;trial<(n==i ? 6:1);trial++){
            if(n==i) pt=launch();
            aa=a*(1+du*l0)/(1-du*pt.den());
            ma=am+du*(a*t0+aa*pt.term());
            m=ma/aa;
            if(n==i) boundary(aa,m);
        }
        assert(n!=i || abs(C-pt.C)<2.e-11*C);
        am=ma; a=aa;
        assert(pt.p>0 && pt.r>left.r && a>0 && mlight(pt.r,m)>0);
        if(n>lo+1 || !crossed) {
            double action=(pt.p+left.p)*(pt.r-left.r)-(pt.ell+left.ell)*(pt.theta-left.theta);
            maxerr=max(maxerr,abs(action/(dt*(pt.C+left.C))-1));
            minD=min(minD,(pt.r-left.r)/dt);
        }
        gapN+=.5*du*(left.N+pt.N);
        qgap+=.5*du*(left.Q+pt.Q);
        rate[n]=rhs(pt,a,m);
        left=pt;
    }
    double I=out/(cube(T)*C*C), j=I*(1-refl), P=I*(1+refl*mu), dR=C*T*k;
    o={k,m,a,C,b,ms,out,back,j,P,Ps,qr,sourceAcc,qgap,gapN,maxerr,minD,v,
       tagAngle,es,speed,tagC,tagR,dv,frontR,frontVelocity};
    State f{};
    f[s]=Y; f[y]=sourceAcc;
    f[Sigma]=-in.L/cube(S)-3*Y*(E+pe)/S;
    f[R]=dR; f[tau]=C; f[rho]=C*(2*j-3*(1+wallW)*k*z[rho]);
    f[mInner]=-4*(b*in.L+Y*cube(S)*Ps);
    f[mOuter]=-4*C*sq(sq(T))*(sig*j+k*P);
    f[kCheck]=C*(1/sq(T)-2*m/sq(sq(T))-3*(1+wallW)*sig*z[rho]-2*P);
    f[energy]=2*C*cube(T)*j;
    f[wallWork]=3*wallW*sq(T)*z[rho]*dR;
    f[sourceWork]=3*sq(S)*Y*pe;
    f[fresh]=in.L; f[incident]=out/C; f[returned]=refl*out/C;
    f[hit]=back; f[storedQ]=(1-refl)*(in.q+qr); f[freshQ]=in.q;
    f[emittedN]=rays[i].N; f[receivedN]=hitN; f[hitNormal]=speed*back;
    f[impulse]=cube(S)*Ps; f[loadR]=C*cube(T)*P;
    return f;
}
void print(int i,const State& z,const Obs& o) {
    cout<<dt*i;
    for(double x:z) cout<<','<<x;
    for(double x:{o.k,o.m,o.a,o.C,o.b,o.ms,o.out,o.back,o.j,o.P,o.Ps,o.returnQ,
                  o.acc,o.chargeGap,o.inGap,o.rayError,o.spacing,o.v,o.theta,o.es,
                  o.speed,o.C0,o.R0,o.dv,o.frontR,o.frontVelocity}) cout<<','<<x;
    cout<<'\n';
}
int main(int argc,char** argv) {
    assert(argc==5 || argc==6 || argc==9);
    ifstream src(argv[1]);
    string line;
    getline(src,line);
    assert(line=="u,L,w,Q");
    while(getline(src,line)){
        replace(line.begin(),line.end(),',',' ');
        istringstream row(line);
        double t;
        Input x;
        row>>t>>x.L>>x.w>>x.q;
        assert(row && abs(t-.000125*table.size())<1e-13 && x.L>=0 && abs(x.w)<=1);
        table.push_back(x);
    }
    refl=stod(argv[2]); startMu=stod(argv[3]); steps=stoi(argv[4]);
    wallW=argc==9 ? stod(argv[6]):1./3;
    rampStart=argc==9 ? stod(argv[7]):.06;
    rampWidth=argc==9 ? stod(argv[8]):.08;
    assert(rampStart>=0 && rampWidth>0);
    assert(0<=wallW && wallW<=1);
    endMu=(argc>=6 ? stod(argv[5]) : startMu);
    assert(startMu>0 && startMu<=1 && endMu>0 && endMu<=1);
    assert(refl>=0 && refl<=1 && table.size()==4129 && steps>=516 && steps<=33024);
    dt=.516/steps;
    vector<Ray> legs(steps+1), pred(steps+1);
    vector<Rate> a(steps+1),b(steps+1);
    State z{};
    z[s]=1.8; z[R]=2.;
    z[Sigma]=(sqrt(1+sq(z[s]))-sqrt(mlight(z[s],8)))/(2*z[s]);
    z[mInner]=z[mOuter]=8;z[kCheck]=sqrt(sq(1.125)-1-.25+.5);
    int first=0;
    cout<<setprecision(16)<<"u,s,y,Sigma,R,tau,rho,mInner,mOuter,kCheck,energy,wallWork,sourceWork,"
        <<"fresh,incident,returned,hit,storedQ,freshQ,emittedN,receivedN,impulse,loadR,hitNormal,"
        <<"k,m,a,C,b,ms,out,back,j,P,Ps,returnQ,acc,chargeGap,inGap,rayError,spacing,"
        <<"v,theta,es,speed,C0,R0,dv,frontR,frontVelocity\n";
    for(int i=0;i<=steps;i++){
        Obs o{};
        auto f=eval(z,legs,a,i,first,o);
        print(i,z,o);
        if(i==steps) break;
        while(first<i && legs[first+1].r<=z[s]) ++first;
        State yp;
        for(int n=0;n<nvar;n++) yp[n]=z[n]+dt*f[n];
        for(int n=first;n<=i;n++){
            auto r=legs[n];
            r.r+=dt*a[n].r; r.p+=dt*a[n].p; r.theta+=dt*a[n].theta;
            pred[n]=r;
        }
        auto g=eval(yp,pred,b,i+1,first,o);
        for(int n=0;n<nvar;n++) z[n]+=.5*dt*(f[n]+g[n]);
        for(int n=first;n<=i;n++){
            legs[n].r+=.5*dt*(a[n].r+b[n].r);
            legs[n].p+=.5*dt*(a[n].p+b[n].p);
            legs[n].theta+=.5*dt*(a[n].theta+b[n].theta);
        }
    }
}
