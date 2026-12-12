// Coupled finite-band patch. See patch.md for variables, boundary data and limits.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;

using State=array<double,13>;
struct Input {
    double rate,mass,B,left,right,j0,j1,a0,z0;
    // A spatial pair of coordinates is rotated so that only y1 drives the patch.
};
enum {A,H,PHI,U,GAP,X1,X2,Y1,Y2,POT,ROLL,DEBIT,FLUID};
constexpr double eps=2e-25;
inline double fourth(double x){return x*x*x*x;}
inline double V(double phi){double z=phi/.0012; return .01272*z*z*(3-2*z);}
inline double W(const State& z) {
    return .5*(z[X1]*z[X1]+z[Y1]*z[Y1]+z[X2]*z[X2]+z[Y2]*z[Y2]);
}
inline double junction(const State& z){
    double e=V(z[PHI])+.5*z[U]*z[U];
    return fourth(z[A])*(z[H]*z[H]+1/(z[A]*z[A])-e*(2+e))-z[GAP];
}
struct Port {
    double drive,F,R;
    Port(double s,const State& z,const Input& in) {
        const double q=1e6*z[PHI],u=z[U],r=z[PHI]/.0012;
        const double b=95*pow(q*q+.01,-.1)/(1+(q/69)*(q/69));
        const double j=in.j0+(in.j1-in.j0)*(s-in.left)/(in.right-in.left);
        F=j*j; R=(j-b*u)*(j-b*u);
        drive=2*b*j-b*b*u-6*.01272/.0012*r*(1-r);
    }
};
State rhs(double s,const State& z,const Input& in) {
    const double a=z[A],h=z[H],u=z[U],e=V(z[PHI])+.5*u*u;
    const double c=in.B*u, n=3/a, b=in.B*(z[X1]*z[Y1]+z[X2]*z[Y2]);
    const double impulse=b/fourth(a/in.a0);
    const Port port(s,z,in);
    State dz={a*h,1/(a*a)-2*z[GAP]/fourth(a)-(1+e)*3*u*u-port.F-port.R,
              u,port.drive-3*h*u-eps*impulse,
              -2*fourth(a)*((1+e+h)*port.F-(1+e-h)*port.R),
              n*z[Y1],n*z[Y2],(c-n)*z[X1],(c-n)*z[X2],
              z[Y1]*in.a0/a*in.rate,u*b,-impulse,
              a*a*a*(port.F-port.R-3*h*(.5*u*u-V(z[PHI]))-eps*u*impulse)};
    for (auto& item:dz) item/=in.rate;
    return dz;
}
inline State plus_state(State z,double fac,const State& inc) {
    for(size_t i=0;i<z.size();++i) z[i]+=fac*inc[i];
    return z;
}
void drift(double& s,State& z,double ds,const Input& in) {
    auto p=rhs(s,z,in);
    auto q=rhs(s+.5*ds,plus_state(z,.5*ds,p),in);
    auto r=rhs(s+.5*ds,plus_state(z,.5*ds,q),in);
    auto t=rhs(s+ds,plus_state(z,ds,r),in);
    for(size_t i=0;i<z.size();++i) z[i]+=ds*(p[i]+2*(q[i]+r[i])+t[i])/6;
    s+=ds;
}
struct Spin {double k,l,m,wt,x,y,z;};
struct Audit {double work=0,trace=0,extraH=0,extraGap=0,ic=0,ip=0;};
struct Sum { double D=0,M=0,J=0,N=0,err=0; };
inline Sum measure(double A0,double alpha,const vector<Spin>& modes) {
    Sum out;
    for(const auto& v:modes){
        const double b=v.k+A0,m=v.m*alpha;
        const double w=sqrt(v.l*v.l+m*m+b*b);
        const double f2=1+(v.x*v.l+v.y*m+v.z*b)/w;
        out.D+=v.wt*w*f2;
        out.N+=v.wt*f2*.5;
        out.M+=v.wt*v.m*(v.y+m/w);
        out.J+=v.wt*(v.z+b/w);
        out.err=max(out.err,abs(v.x*v.x+v.y*v.y+v.z*v.z-1));
    }
    return out;
}
void pressure(double s,State& z,double ds,const Input& in,double D,double M,Audit& led) {
    // Add the remaining gravity terms. Keep their integrals before multiplication
    // by eps because they are unresolvable compared to the stored bulk variables.
    const double a=z[A],alpha=a/in.a0,u=z[U],e=V(z[PHI])+.5*u*u;
    const double r=(W(z)+in.z0+D)/fourth(alpha);
    const double trace=alpha*M/fourth(alpha);
    const Port p(s,z,in);
    const double h=-(3*r*u*u+(1+e+eps*r)*(4*r-trace))*ds/in.rate;
    const double m=-2*fourth(a)*r*(p.F-p.R)*ds/in.rate;
    z[H]+=eps*h; z[GAP]+=eps*m;
    led.extraH+=h; led.extraGap+=m;
    led.trace+=alpha*z[H]*M*ds/in.rate;
}
void rotate(double s,State& z,double ds,const Input& in,vector<Spin>& modes,Audit& led) {
    const double alpha=z[A]/in.a0,t=ds/alpha,delta=z[POT];
    double D=0,M0=0,M1=0,ic=0,ip=0;
    for(auto& v:modes){
        const double b=v.k+delta,m=v.m*alpha;
        const double w=sqrt(v.l*v.l+m*m+b*b);
        const double hx=v.l/w,hy=m/w,hz=b/w;
        const double dot=hx*v.x+hy*v.y+hz*v.z;
        const double theta=2*w*t,ct=cos(theta),st=sin(theta);
        const double vx=hy*v.z-hz*v.y,vy=hz*v.x-hx*v.z,vz=hx*v.y-hy*v.x;
        const double r=(1-ct)*dot;
        ic+=v.wt*t*hz*(1+dot);
        ip+=v.wt*((v.z-hz*dot)*st+vz*(1-ct))/(2*w);
        D+=v.wt*w*(1+dot);
        M0+=v.wt*v.m*(v.y+hy);
        v.x=ct*v.x+st*vx+hx*r;
        v.y=ct*v.y+st*vy+hy*r;
        v.z=ct*v.z+st*vz+hz*r;
        M1+=v.wt*v.m*(v.y+hy);
    }
    pressure(s,z,.5*ds,in,D,M0,led);
    double impulse=ic+ip;
    led.ic+=ic;led.ip+=ip;
    led.work+=impulse*(z[Y1]-.5*impulse);
    z[Y1]-=impulse;
    pressure(s,z,.5*ds,in,D,M1,led);
}
int main() {
    cout<<setprecision(17);
    Input in; State z{};
    cin>>in.rate>>in.mass>>in.B>>in.left>>in.right>>in.j0>>in.j1>>in.a0>>in.z0;
    for(int i=0;i<9;++i) cin>>z[i];
    int per,stop,num;
    cin>>per>>stop>>num;
    vector<Spin> modes;
    for(int i=0;i<num;++i){
        double k,l,wt; cin>>k>>l>>wt;
        const double w=sqrt(k*k+l*l+in.mass*in.mass);
        for(double m:{-in.mass,in.mass}) modes.push_back({k,l,m,wt,-l/w,-m/w,-k/w});
    }
    if(!cin || in.right<stop+1./per || per<1) return 1;
    Audit led;
    const double a1=1/(2-cbrt(2.)),a2=1-2*a1,dt=1./per;
    const double start_wave=W(z),start_e=pow(z[A],3)*(V(z[PHI])+.5*z[U]*z[U]);
    double s=0,err=0,s_norm=0,mat_err=0,j_err=0,fluid_err=0;
    double prev=z[Y1],max_pot=0;
    for(int step=0;step<=stop*per;++step){
        if(step){
            drift(s,z,.5*a1*dt,in); rotate(s,z,a1*dt,in,modes,led);
            drift(s,z,.5*(a1+a2)*dt,in); rotate(s,z,a2*dt,in,modes,led);
            drift(s,z,.5*(a1+a2)*dt,in); rotate(s,z,a1*dt,in,modes,led);
            drift(s,z,.5*a1*dt,in);
            if(prev*z[Y1]<0) cout<<"zero "<<(step-1+prev/(prev-z[Y1]))/per<<"\n";
            prev=z[Y1];
            max_pot=max(max_pot,abs(z[POT]));
        }
        if(step%(per/4)==0){
            const double alpha=z[A]/in.a0;
            auto obs=measure(z[POT],alpha,modes);
            const double r=obs.D+W(z)-start_wave-led.trace-z[ROLL];
            err=max(err,abs(r)); mat_err=max(mat_err,abs(obs.D-led.trace-led.work));
            s_norm=max(s_norm,obs.err); j_err=max(j_err,abs(junction(z)));
            fluid_err=max(fluid_err,abs(pow(z[A],3)*(V(z[PHI])+.5*z[U]*z[U])-start_e-z[FLUID]));
            if(step%per==0)
                cout<<"state "<<step/per<<" "<<z[Y1]/(alpha*alpha)<<" "<<z[POT]<<" "<<W(z)<<" "<<obs.D<<" "<<obs.J<<" "<<led.work<<" "<<z[ROLL]<<" "<<led.trace<<" "<<obs.N<<" "<<r<<"\n";
        }
    }
    cout<<"errors "<<err<<" "<<mat_err<<" "<<s_norm<<" "<<j_err<<" "<<fluid_err<<" "<<max_pot<<"\n";
    cout<<"end "<<z[A]<<" "<<z[H]<<" "<<z[PHI]<<" "<<z[U]<<" "<<z[GAP]<<" "<<z[DEBIT]<<" "<<led.extraH<<" "<<led.extraGap<<" "<<led.ic<<" "<<led.ip<<"\n";
}
