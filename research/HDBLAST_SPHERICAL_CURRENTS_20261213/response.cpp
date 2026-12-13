// Linearized pair current about a smooth electric short wave.
// No kinetic solver data enter the right hand side.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846;
constexpr double pref=.303*.303/(2*pi*pi*pi);
constexpr double xs=1e-19;
const double xl=sqrt(.999e-35);
enum {A,H,M,PHI,U,P,V,B0,W0,B1,W1,K0,K1,R0,R1,T0,T1,KS,RS,U0,U1,E0,E1,D0,D1,NUM};
using Z=array<double,NUM>;
double mu, rate, a0, g, h, cutoff;
int variant;
vector<double> tx,jx;
struct Ring {double beta,d,r,t;};
vector<Ring> geometry;
struct Sample {double beta, p,b0,b1,bq,f0,f1,u0,u1,l2,i0,i1;};
vector<Sample> pop;
struct Current { double J=0,L0=0,T0=0,L1=0,T1=0,G0=0,G1=0; };
double inc(double s){
    auto i=upper_bound(tx.begin(),tx.end(),s/rate)-tx.begin();
    if(!i||size_t(i)>=tx.size())throw runtime_error("input range");
    return jx[i-1]+(s/rate-tx[i-1])/(tx[i]-tx[i-1])*(jx[i]-jx[i-1]);
}
Z rhs(double s, const Z& z, Current j={}){
    double a=z[A],al=a/a0,H0=z[H],m=z[M],p=z[PHI],u=z[U],f=p/.0012;
    double q=1.e6*p,y=inc(s),b=95*pow(q*q+.01,-.1)/(1+(q/69)*(q/69));
    double F=y*y,G=(y-b*u)*(y-b*u),e=.5*u*u+.01272*f*f*(3-2*f);
    Z k{};
    k[A]=a*H0/rate;k[H]=(1/(a*a)-2*m/(a*a*a*a)-(1+e)*3*u*u-F-G)/rate;
    k[M]=-2*a*a*a*a*((1+e+H0)*F-(1+e-H0)*G)/rate;
    k[PHI]=u/rate;k[U]=(2*b*y-(b*b+3*H0)*u-6*.01272/.0012*f*(1-f))/rate;
    double Xs=xs+12*z[P]/(a0*rate),X0=xl+3*z[B0]/(a0*rate),X1=xl+3*z[B1]/(a0*rate);
    k[P]=z[V]/al;k[V]=(g*u-12/a)*Xs/rate-j.J/al;
    k[B0]=z[W0]/al;k[W0]=(g*u-3/a)*X0/rate-(j.L0+j.T0)/al;
    k[B1]=z[W1]/al;k[W1]=(g*u-3/a)*X1/rate-(j.L1+j.T1)/al;
    k[K0]=k[B0]*(j.L0+j.T0); k[K1]=k[B1]*(j.L1+j.T1);
    k[T0]=k[B0]*j.T0;k[T1]=k[B1]*j.T1;
    k[R0]=g*u/rate*X0*z[W0];k[R1]=g*u/rate*X1*z[W1];
    k[KS]=k[P]*j.J;k[RS]=g*u/rate*Xs*z[V];
    k[U0]=k[B0]*j.G0;k[U1]=k[B1]*j.G1;
    k[E0]=al*k[B0]*(j.L0+j.T0-j.G0);k[E1]=al*k[B1]*(j.L1+j.T1-j.G1);
    k[D0]=al*k[B0]*j.G0;k[D1]=al*k[B1]*j.G1;
    return k;
}
// Half the endpoint plus the difference between a constant-field velocity
// sum and its zero-inertia limit, and its logarithmic mass derivative.
pair<double,double> defect(double r){
    constexpr double n=36;
    double x=r*r, S=.5, D=0;
    for(double i=1;i<n;i++){
        double a=1/sqrt(i*i+x);
        S+=x*a*a/(1+i*a);
        D+=x*i*a*a*a;
    }
    double a=1/sqrt(n*n+x);
    S+=x*a/(1+n*a)+.5*x*a*a/(1+n*a)+x*a*a*a/12;
    D+=x*a+.5*x*n*a*a*a+(2*x*a*a*a-3*x*x*pow(a,5))/12;
    return {S,D};
}
Current histories(const Z& z){
    double a=z[A]/a0,m=mu*a,h0=h/a;
    if(!(z[V]>0))throw runtime_error("short reversal");
    Current j;
    for(const auto& c:pop){
        double P12=c.beta*(z[P]-c.p),inv=1/sqrt(m*m+c.l2+P12*P12);
        double v=P12*inv,L=(m*m+.5*c.l2)*inv*inv*inv;
        j.J+=c.bq*v;
        j.G0+=c.f0*v;j.G1+=c.f1*v;
        double d0=c.u0*(z[B0]-c.b0),d1=c.u1*(z[B1]-c.b1);
        // Rotation of the birth plane and the change in birth width
        // cancel in the total. Retain them in the two directional pieces.
        double a=.5*c.l2*inv*inv*inv;
        double rot0=(c.i0*P12-d0)*a,rot1=(c.i1*P12-d1)*a;
        j.L0+=c.f0*v+d0*L-rot0;j.T0+=d0*inv+rot0;
        j.L1+=c.f1*v+d1*L-rot1;j.T1+=d1*inv+rot1;
    }
    for(auto c:geometry){
        double v=c.beta*z[V],k=pi*mu*mu*a*a/v;
        if(k>cutoff)continue;
        double Q=pref*v*v*exp(-k)*h0*c.r;
        double bq=c.beta*Q,u0=Q*c.d,u1=Q*(1-c.d);
        double f0=u0*(2+k)*z[W0]/v,f1=u1*(2+k)*z[W1]/v;
        if(variant==1)f0=f1=0;
        double l2=c.t*v/pi;
        pop.push_back({c.beta,z[P],z[B0],z[B1],bq,f0,f1,u0,u1,l2,
                       u0*z[W0]/v,u1*z[W1]/v});
        auto [S,D]=defect(sqrt(m*m+l2)/(h0*v));
        D*=(m*m+.5*l2)/(m*m+l2);
        j.J+=bq*S;
        j.G0+=f0*S;j.G1+=f1*S;
        j.L0+=f0*S-u0*z[W0]/v*D;j.T0+=u0*z[W0]/v*S;
        j.L1+=f1*S-u1*z[W1]/v*D;j.T1+=u1*z[W1]/v*S;
    }
    if(variant==2)j.T0=j.T1=0;
    return j;
}
int main(){
    int n,ng;
    Z z{};
    cin>>rate>>mu>>g>>h>>cutoff>>variant;
    cin>>z[A]>>z[H]>>z[M]>>z[PHI]>>z[U]>>n>>ng;
    a0=z[A];
    tx.resize(n);jx.resize(n);geometry.resize(ng);
    for(int i=0;i<n;i++)cin>>tx[i]>>jx[i];
    for(auto& c:geometry){cin>>c.d>>c.r>>c.t;c.beta=sqrt(11.)*pow(c.d,5);}
    if(!cin)return 2;
    auto add=[](Z z,double h,const Z& k){for(int j=0;j<NUM;j++)z[j]+=h*k[j];return z;};
    double s=0;
    while(s<384000){
        auto k=rhs(s,z);
        auto l=rhs(s+h/2,add(z,h/2,k));
        auto m=rhs(s+h/2,add(z,h/2,l));
        auto n=rhs(s+h,add(z,h,m));
        for(int i=0;i<NUM;i++)z[i]+=h*(k[i]+2*l[i]+2*m[i]+n[i])/6;
        s+=h;
    }
    cout<<setprecision(17);
    Z p1{},p2{},p3{};
    for(int row=0;s<=550032;row++,s+=h){
        auto j=histories(z);
        auto k=rhs(s,z,j);
        cout<<s;
        for(double v:z)cout<<' '<<v;
        cout<<' '<<j.J<<' '<<j.L0<<' '<<j.T0<<' '<<j.L1<<' '<<j.T1<<' '<<j.G0<<' '<<j.G1<<'\n';
        if(row<3){
            auto l=rhs(s+h/2,add(z,h/2,k));
            auto m=rhs(s+h/2,add(z,h/2,l));
            auto n=rhs(s+h,add(z,h,m));
            for(int i=0;i<NUM;i++)z[i]+=h*(k[i]+2*l[i]+2*m[i]+n[i])/6;
        }else{
            for(int i=0;i<NUM;i++)z[i]+=h*(55*k[i]-59*p1[i]+37*p2[i]-9*p3[i])/24;
        }
        p3=p2;p2=p1;p1=k;
    }
    cerr<<pop.size()<<" samples\n";
}
