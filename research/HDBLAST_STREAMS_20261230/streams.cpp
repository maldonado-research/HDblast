// Two gravitating radial null streams with moving timelike boundaries.
// c++ -O3 -std=c++17 streams.cpp -o streams
// ./streams launch.csv 0.5 4128 > half.csv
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
struct Ray { double r,D,L,q; };  // coordinate, label derivative, outward power and charge at creation
struct Rate { double r,D; };
enum Var {s,y,Sigma,R,tau,rho,mInner,mOuter,kCheck,energy,wallWork,sourceWork,
          fresh,incident,returned,hit,storedQ,freshQ,dustQ,amplitude,impulse,loadR,nvar};
using State=array<double,nvar>;
struct Obs {
    double k,m,a,C,b,ms,out,back,j,P,Ps,returnQ,acc,chargeGap,ampGap,rayError,spacing;
};
double cube(double x) {return x*x*x;}
double sq(double x) {return x*x;}
double refl,dt;
int steps;
double mlight(double r,double m){return 1+r*r-m/(r*r);}

// Along inward rays, r'=-H/2 and D'=-H_r D/2. Integrate the two
// radial gravitational constraints over ray labels from the moving source.
State eval(const State &z, vector<Ray> &rays, vector<Rate> &rate, int i,int first,Obs &o) {
    auto in=load(i,steps);
    double S=z[s],Y=z[y],E=z[Sigma],T=z[R],sig=1.125+z[rho];
    double A=sqrt(1+S*S+Y*Y), b=A-2*S*E, pe=in.w*E;
    double ms=S*S*(A*A-b*b), a=1/(b+Y), am=a*ms;
    assert(S>0 && S<T && E>0 && b>abs(Y) && ms>0 && z[rho]>=0);
    int lo=first;
    while(lo+1<i && rays[lo+1].r<=S) ++lo;
    bool crossed=lo<i && rays[lo].r<=S;
    // Sub-cell intersection with the emitter. No returning stream in
    // the initially empty part between the source and the first light ray.
    double w=0,back=0,qr=0,frac=0;
    Ray left=rays[lo];
    if(crossed){
        assert(lo+1<i);
        auto next=rays[lo+1];
        frac=(S-left.r)/(next.r-left.r);
        assert(frac>=0 && frac<=1);
        left={S,left.D+frac*(next.D-left.D),left.L+frac*(next.L-left.L),
              left.q+frac*(next.q-left.q)};
        w=.5*(b+Y)/left.D;
        back=w*w*refl*left.L;
        qr=w*refl*left.q;
    }
    double out=in.L+back;
    double Ps=(in.L+2*back)/cube(S);
    double sourceAcc=A*((3*b*pe/S-Ps)/E-2*E)-S;
    // Continue the one bracketing ray just past the edge with the
    // nearest gap metric. It is discarded once its successor crosses.
    for(int n=first;n<=lo && n<i;n++){
        double x=rays[n].r;
        rate[n]={-.5*a*mlight(x,ms),-a*(x+ms/cube(x))*rays[n].D};
    }
    if(i==0) left={T,1.,0.,0.};
    double vgap=0,qgap=0,minD=1e9,maxerr=0;
    double k=0,C=0,m=ms,D=1.;
    auto boundary=[&](double aa,double mm){
        k=sqrt(sig*sig-1-1/sq(T)+mm/sq(sq(T)));
        C=aa*T*(sig+k);
        D=.5*C*T*(sig+k);
        assert(k>0 && D>0);
    };
    boundary(a,ms);
    for(int n=lo+1;n<=i;n++){
        double h=(n==lo+1 ? (1-frac)*dt:dt);
        auto &pt=rays[n];
        double l0=refl*left.L/(left.D*sq(left.r));
        double aa=0, ma=0;
        // Only the last trapezoid contains an unknown endpoint D.
        for(int trial=0;trial<(n==i ? 6:1);trial++){
            if(n==i) pt={T,D,out,in.q+qr};
            double l1=refl*pt.L/(pt.D*sq(pt.r));
            aa=a*(1+h*l0)/(1-h*l1);
            ma=am+h*(a*l0*sq(left.r)*(1+sq(left.r))+aa*l1*sq(pt.r)*(1+sq(pt.r)));
            m=ma/aa;
            if(n==i) boundary(aa,m);
        }
        assert(n!=i || abs(D-pt.D)<2.e-11*D);
        am=ma; a=aa;
        assert(pt.D>0 && pt.r>left.r && a>0 && mlight(pt.r,m)>0);
        if(n>lo+1) maxerr=max(maxerr,abs((pt.r-left.r)/(.5*dt*(pt.D+left.D))-1));
        minD=min(minD,pt.D);
        vgap+=.5*h*(sqrt(refl*left.L)+sqrt(refl*pt.L));
        qgap+=.5*h*refl*(left.q+pt.q);
        rate[n]={-.5*a*mlight(pt.r,m),-a*(pt.r+m/cube(pt.r))*pt.D};
        left=pt;
    }
    if(i==0){
        rays[0]={T,D,out,in.q+qr};
        rate[0]={-.5*a*mlight(T,m),-a*(T+m/cube(T))*D};
        minD=D;
    }
    double I=out/(cube(T)*C*C), j=I*(1-refl), P=I*(1+refl), dR=C*T*k;
    o={k,m,a,C,b,ms,out,back,j,P,Ps,qr,sourceAcc,qgap,vgap,maxerr,minD};
    State f{};
    f[s]=Y; f[y]=sourceAcc;
    f[Sigma]=-in.L/cube(S)-3*Y*(E+pe)/S;
    f[R]=dR; f[tau]=C; f[rho]=C*(2*j-4*k*z[rho]);
    f[mInner]=-4*(b*in.L+Y*cube(S)*Ps);
    f[mOuter]=-4*C*sq(sq(T))*(sig*j+k*P);
    f[kCheck]=C*(1/sq(T)-2*m/sq(sq(T))-4*sig*z[rho]-2*P);
    f[energy]=2*C*cube(T)*j;
    f[wallWork]=sq(T)*z[rho]*dR;
    f[sourceWork]=3*sq(S)*Y*pe;
    f[fresh]=in.L; f[incident]=out/C; f[returned]=refl*out/C;
    f[hit]=back; f[storedQ]=(1-refl)*(in.q+qr); f[freshQ]=in.q; f[dustQ]=refl*(in.q+qr)-qr;
    f[amplitude]=sqrt(refl*out)-sqrt(back);
    f[impulse]=cube(S)*Ps; f[loadR]=C*cube(T)*P;
    return f;
}
void print(int i,const State& z,const Obs& o) {
    cout<<dt*i;
    for(double x:z) cout<<','<<x;
    for(double x:{o.k,o.m,o.a,o.C,o.b,o.ms,o.out,o.back,o.j,o.P,o.Ps,o.returnQ,
                  o.acc,o.chargeGap,o.ampGap,o.rayError,o.spacing}) cout<<','<<x;
    cout<<'\n';
}
int main(int argc,char** argv) {
    assert(argc==4);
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
    refl=stod(argv[2]); steps=stoi(argv[3]);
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
        <<"fresh,incident,returned,hit,storedQ,freshQ,dustQ,amplitude,impulse,loadR,"
        <<"k,m,a,C,b,ms,out,back,j,P,Ps,returnQ,acc,chargeGap,ampGap,rayError,spacing\n";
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
            pred[n]={r.r+dt*a[n].r,r.D+dt*a[n].D,r.L,r.q};
        }
        auto g=eval(yp,pred,b,i+1,first,o);
        for(int n=0;n<nvar;n++) z[n]+=.5*dt*(f[n]+g[n]);
        for(int n=first;n<=i;n++){
            legs[n].r+=.5*dt*(a[n].r+b[n].r);
            legs[n].D+=.5*dt*(a[n].D+b[n].D);
        }
    }
}
