// Shared-metric propagation in source labels. Causal response and angular taper. See transport.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
namespace {
constexpr double e=1.8, z0=.40539201703575862, lambda=1.125;
constexpr double t1=3.671418026706, pi=3.141592653589793;
const double A=hypot(1.,e), g=3*A/e-e/A, sig0=(A-sqrt(A*A-8/(e*e)))/(2*e);
#define check(b) do {if(!(b)) throw runtime_error(#b);} while(0)
double sq(double a){return a*a;}
double gate(double s){
    if(s<=.52||s>=.697) return 0;
    if(s>=.60&&s<=.635) return 1;
    return sq(sq(sin(pi*(s<.60?(s-.52)/.16:(.697-s)/.124))));
}
constexpr double floor_q=1e-8;
double lag=0, taper=0;
int kernel=0;
// Convolve the command with exp(-v), v=(s-s')/lag. Split at all joins.
double filtered(double s){
    if(kernel==1) return gate(s-lag);
    if(lag==0 || s<=.52) return gate(s);
    const double abscissa[]={.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363};
    const double weight[]={.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763};
    double total=0,left=0;
    for(double edge:{.697,.635,.60,.52}){
        if(s<=edge) continue;
        double right=min(42.,(s-edge)/lag);
        int n=max(1,int(ceil((right-left)*max(1.,lag/.01))));
        double h=.5*(right-left)/n;
        for(int j=0;j<n;++j){
            double mid=left+(2*j+1)*h;
            for(int k=0;k<4;++k)
                for(double sign:{-1.,1.}){
                    double v=mid+sign*h*abscissa[k];
                    total+=h*weight[k]*exp(-v)*gate(s-lag*v);
                }
        }
        if(right>=42) break;
        left=right;
    }
    check(total>=0&&total<1+2e-14);
    return total;
}
double response(double s){
    if(kernel==2) return .25*filtered(s)+.75*filtered(s-.12);
    if(kernel==3) return .75*filtered(s-.06)+.25*filtered(s-.18);
    if(kernel==4) return .25*filtered(s)+.75*filtered(s-.0474);
    if(kernel==5) return .75*filtered(s-.0237)+.25*filtered(s-.0711);
    return filtered(s);
}
constexpr double ramp=.1;
double power(double s){
    return s<ramp?.5*(1-cos(pi*s/ramp)):1;
}
double sigma(double s){
    double age=s<ramp?.5*(s-ramp/pi*sin(pi*s/ramp)):s-.5*ramp;
    return g/(8+(g/sig0-8)*exp(g*age));
}
double invb(double s){return 1/(A-2*e*sigma(s));}

// Mirrored cubic changes of variable from the two ends to the midpoint.
double shape(double u){return u+taper*(cbrt(u)+1-cbrt(1-u));}
pair<double,double> node(int i,int n){
    check(n>=4&&n%2==0);
    n/=2;
    bool high=i>=n;
    if(high) i=2*n-1-i;
    double x=cos(pi*(i+.75)/(n+.5)),d=0;
    for(int k=0;k<14;++k){
        double p=1,v=x;
        for(int j=2;j<=n;++j){double r=((2*j-1)*x*v-(j-1)*p)/j;p=v;v=r;}
        d=n*(p-x*v)/(1-x*x);
        if(abs(v/d)<3e-16) break;
        x-=v/d;
    }
    double y=(1-x)/2;
    double u=.5*y*y*y;
    return {shape(high?1-u:u),1.5*y*y/((1-x*x)*d*d)};
}
struct Ray {double T,k;}; // characteristic clock and fractional Kodama energy shift
struct State {
    vector<Ray> ray;
    double z=z0,T=0,X=lambda+sqrt(lambda*lambda-1-z0*z0+8*sq(sq(z0)));
    double work=0,raw=0,flux=0,dilution=0,loss=0;
    explicit State(int n):ray(n){}
    void add(const State& y,const State& v,double h){
        for(size_t i=0;i<ray.size();++i)
            ray[i]={y.ray[i].T+h*v.ray[i].T,y.ray[i].k+h*v.ray[i].k};
        z=y.z+h*v.z;T=y.T+h*v.T;X=y.X+h*v.X;work=y.work+h*v.work;
        raw=y.raw+h*v.raw;flux=y.flux+h*v.flux;dilution=y.dilution+h*v.dilution;loss=y.loss+h*v.loss;
    }
};
struct Input {double L0,rate,loss0;};
struct Grid {
    double T,L,rate,inv,mu,chi,B,slope; // B=d_i/(2 f²)
    double m,mt,l,lt;           // two primitives and their T derivatives
};
struct Pair {double value,slope;};
Pair cubic(double a,double b,double da,double db,double w,double v){
    double r=(b-a)/w;
    double c=3*r-2*da-db,d=da+db-2*r;
    return {a+w*v*(da+v*(c+v*d)),da+v*(2*c+3*v*d)};
}
double speed(double L,double F){double c=sqrt(1-L*F);return L/(c*(1+c));}
double cost(double L,double F,double z4){
    double c=sqrt(1-L*F);
    return .5*z4*sq(L/(1+c))/c;
}
struct Sample {double z,R,Y,m,work,heat,flux,dilution,loss,slow,fast;};
struct Run {
    int n,a,N,first;
    double ds,delta,width,minjac=1,maxshift=0,mincos=1,cons=0,front=0;
    State y,v1,v2,v3,v4,temp;
    vector<Grid> p;
    vector<Input> source;
    Run(int steps,int angles,double tilt,double scale,double last):
        n(lround(steps*last)),a(angles),N((n+1)*a),first(0),ds(1./steps),delta(tilt),width(scale),
        y(N),v1(N),v2(N),v3(N),v4(N),temp(N),p(N),source(N){
        check(a>=1&&a<=128&&n>=80&&last<=.8&&last>=.73&&delta>=0&&delta<=.005&&width>=0&&width<=5);
        vector<double> move(n+1);
        for(int i=0;i<=n;++i) move[i]=delta*response(i*ds);
        double total=0;
        for(int j=0;j<a;++j){
            auto [u,w]=node(j,a);
            total+=w;
            double t=0;
            for(int i=0;i<=n;++i){
                int l=j*(n+1)+i;
                double s=i*ds,S=sigma(s),b=A-2*e*S,J=S*(g-8*S);
                double h=move[i],q=floor_q+pow(h*(2-h),1.5)+width*u*1.01*J/(4000*pow(S/.10278215,2.5));
                double L=sq(e/b)*sq(cbrt(q));
                if(i) t+=ds*(invb(s-ds)+4*invb(s-.5*ds)+1/b)/6;
                y.ray[l]={t,0};
                source[l]={L,w*4*e*e*e*b*J*power(s),w*(8-e*e*(A*A-b*b))};
            }
        }
        check(abs(total-1)<2e-13);
    }
    // Integrate M_i dT and M_i d_i/(2f²) dT on each stream.
    // Separate the known primitive of emission from the small exchange.
    void primitives(const State& u,double z2){
        double z4=z2*z2;
        for(int j=0;j<N;j+=n+1){
            Grid* b=&p[j]; double corr=0;
            for(int i=0;i<=n;++i){
                int k=i+j;
                auto &t=b[i];auto v=u.ray[k];auto d=source[k];
                t.T=v.T;t.L=d.L0/sq(1+v.k);t.rate=d.rate*(1+v.k);
                if(i){
                    corr+=.5*ds*(v.k*d.rate+u.ray[k-1].k*source[k-1].rate);
                    check(t.T>b[i-1].T);
                }
                t.m=d.loss0+corr;t.mu=8;t.chi=0;
                maxshift=max(maxshift,abs(v.k));
            }
            for(int i=0;i<=n;++i){
                double jac;
                if(i==0) jac=(-3*b[0].T+4*b[1].T-b[2].T)/2;
                else if(i==n) jac=(3*b[n].T-4*b[n-1].T+b[n-2].T)/2;
                else if(i==1||i==n-1) jac=(b[i+1].T-b[i-1].T)/2;
                else jac=(8*(b[i+1].T-b[i-1].T)-b[i+2].T+b[i-2].T)/12;
                minjac=min(minjac,jac/ds);
                check(jac>0);
                b[i].inv=ds/jac;
                b[i].slope=i==0?(b[1].L-b[0].L)/jac:
                    i==n?(b[n].L-b[n-1].L)/jac:(b[i+1].L-b[i-1].L)/(2*jac);
                b[i].mt=b[i].rate*b[i].inv;
            }
        }
        // Invert each stream's clock at the knots of every other stream.
        for(int j=0;j<N;j+=n+1){
            Grid *b=&p[j];
            for(int k=0;k<N;k+=n+1){
                int l=0;
                for(int i=k;i<=k+n;++i){
                    double T=p[i].T;
                    if(T<b[0].T) continue;
                    if(T>=b[n].T){p[i].mu-=b[n].m;continue;}
                    while(T>b[l+1].T) ++l;
                    Grid &r=b[l],&s=b[l+1];
                    double w=s.T-r.T;
                    p[i].mu-=cubic(r.m,s.m,r.mt,s.mt,w,(T-r.T)/w).value;
                }
            }
        }
        for(int j=0;j<N;j+=n+1){
            for(int i=j;i<=j+n;++i){
                Grid& t=p[i];
                double F=1+z2-t.mu*z4;
                check(F>0&&t.mu>0&&t.mu<=8.000001&&1-t.L*F>.9);
                t.B=cost(t.L,F,z4);t.lt=t.mt*t.B;
                t.l=i==j?0:p[i-1].l+.5*ds*(t.B*t.rate+p[i-1].B*p[i-1].rate);
            }
        }
    }
    void sweep(const State& u,State& out,double z,double rate){
        for(int i=0;i<N;++i) out.ray[i].k=0;
        for(int j=0;j<N;j+=n+1){
            Grid *b=&p[j];
            for(int k=0;k<N;k+=n+1){
                int l=0;
                if(k==j){
                    for(int i=0;i<=n;++i) b[i].chi+=b[i].l;
                    continue;
                }
                for(int i=k;i<=k+n;++i){
                    auto &v=p[i];double T=v.T;
                    if(T<b[0].T) continue;
                    if(T>=b[n].T){v.chi+=b[n].l;continue;}
                    while(T>b[l+1].T) ++l;
                    Grid &r=b[l],&s=b[l+1];
                    double w=s.T-r.T,x=(T-r.T)/w;
                    auto m=cubic(r.m,s.m,r.mt,s.mt,w,x);
                    // interpolate the rate itself to avoid differentiating a trapezoid
                    v.chi+=cubic(r.l,s.l,r.lt,s.lt,w,x).value;
                    out.ray[i].k+=m.slope*(v.B-(r.B+x*(s.B-r.B)));
                }
            }
        }
        double balance=0,z2=z*z;
        for(int i=0;i<N;++i){
            auto& v=p[i];
            double F=1+z2-v.mu*z2*z2;
            out.ray[i].T=rate*(v.chi+speed(v.L,F));
            out.ray[i].k*=rate*(1+u.ray[i].k);
            balance+=source[i].rate*u.ray[i].k*ds*((i%(n+1)==0||i%(n+1)==n)?.5:1.);
        }
        cons=max(cons,abs(balance));
    }

    // Fields at the absorber. X=S+H avoids a large derivative jump at first light.
    Sample wall(const State& u,State& v){
        double z=u.z,z2=z*z,z4=z2*z2,mu=8,chi=0,slow=1,fast=0;
        array<double,128> L{},M{};
        for(int j=0;j<a;++j){
            Grid* b=&p[j*(n+1)];
            double T=u.T;
            if(j>=first) continue;
            check(T>=b[0].T-2e-12 && T<b[n].T);
            T=max(T,b[0].T);
            Grid* r=upper_bound(b,b+n+1,T,[](double t,const Grid& k){return t<k.T;})-1;
            Grid* s=r+1;
            double w=s->T-r->T,x=(T-r->T)/w;
            auto m=cubic(r->m,s->m,r->mt,s->mt,w,x);
            mu-=m.value;M[j]=m.slope;
            check(M[j]>-1e-8);
            chi+=cubic(r->l,s->l,r->lt,s->lt,w,x).value;
            L[j]=max(0.,cubic(r->L,s->L,r->slope,s->slope,w,x).value);
            double label=(r-b+x)*ds;
            slow=min(slow,label);fast=max(fast,label);
        }
        double F=1+z2-mu*z4,S=(u.X+F/u.X)/2,H=u.X-S,R=S-lambda;
        double Q=0,D=0,loss=0;
        check(H>0&&F>0);
        v.z=-z*H;
        v.T=z/u.X+chi*z*H;
        for(int j=0;j<a;++j) if(M[j]>0){
            double c=sqrt(1-L[j]*F);
            double cosine=(S*c-H)/(S-H*c);
            mincos=min(mincos,cosine);
            check(cosine>0);
            double shell=M[j]*(z/u.X-z*H*speed(L[j],F));
            double q=shell*z4*(S-H*c)/(2*F);
            loss+=shell;Q+=q;D+=q*(1-cosine);
        }
        v.X=2*(lambda*lambda-1)-2*sq(u.X-lambda)-z2+D;
        v.flux=Q;v.raw=Q/(z*z2);v.dilution=4*H*R;v.loss=loss;
        v.work=H*R/(z*z2);
        return {z,R,R/z4,mu,u.work,u.work+R/(z*z2),u.flux,u.dilution,u.loss,slow,fast};
    }
    void rhs(const State& u,State& v,double x){
        double z=x<0?u.z:1/e-x;
        primitives(u,z*z);
        if(x<0) wall(u,v);
        else v.T=v.z=v.X=v.raw=v.work=v.flux=v.loss=v.dilution=0;
        sweep(u,v,z,x<0?-v.z:1);
    }
    void advance(double h,double x=-1){
        rhs(y,v1,x);
        temp.add(y,v1,.5*h);rhs(temp,v2,x<0?-1:x+.5*h);
        temp.add(y,v2,.5*h);rhs(temp,v3,x<0?-1:x+.5*h);
        temp.add(y,v3,h);rhs(temp,v4,x<0?-1:x+h);
        y.add(y,v1,h/6);y.add(y,v2,h/3);y.add(y,v3,h/3);y.add(y,v4,h/6);
    }
    // Land on each angular node's first arrival, advancing only streams
    // already present. Consecutive node fronts are in increasing q order.
    double onset(){
        State saved=y;
        double t=0;
        for(int j=0;j<a;++j){
            int l=j*(n+1);
            double gap=y.ray[l].T-y.T;
            check(gap>=-1e-12);
            if(gap>1e-14){
                saved=y;
                double h=gap*y.X/y.z;
                for(int rep=0;rep<6;++rep){
                    y=saved;
                    advance(h);
                    double err=y.ray[l].T-y.T;
                    if(abs(err)<1e-14) break;
                    h+=err/(v4.T-v4.ray[l].T);
                }
                check(h>0&&abs(y.ray[l].T-y.T)<2e-13);
                t+=h;
            }
            first=j+1;
        }
        return t;
    }
    void run(int res){
        int pre=max(4,res/2);
        double h=(1/e-z0)/pre;
        for(int i=0;i<pre;++i) advance(h,h*i);
        double t=onset();
        front=t;check(t<.002);
        Sample prev{z0,0,0,8,0,0,0,0,0,0,0};
        for(double goal:{.002,t1-1,t1,t1+1}){
            int count=goal==.002?max(4,res/2):int(ceil((goal-t)*res));
            for(int i=0;i<count;++i) advance((goal-t)/count);
            t=goal;
            primitives(y,y.z*y.z);
            auto s=wall(y,temp);
            double q=s.R-prev.R+s.dilution-prev.dilution;
            double mass=s.loss-prev.loss+s.m-prev.m;
            cout<<setprecision(15)<<delta<<" "<<width<<" "<<a<<" "<<n<<" "<<res<<" "<<t
                <<" "<<q<<" "<<s.flux-prev.flux<<" "<<s.R<<" "<<s.Y<<" "<<s.m
                <<" "<<s.work<<" "<<s.heat<<" "<<s.heat-s.work<<" "<<s.z
                <<" "<<s.slow<<" "<<s.fast<<" "<<mass
                <<" "<<minjac<<" "<<mincos<<" "<<maxshift<<" "<<cons<<" "<<y.raw<<" "<<front<<"\n";
            prev=s;
        }
    }
};
}
int main(int argc,char**argv){
    if(argc!=9) return 2;
    int res=stoi(argv[3]);check(res>0);
    lag=stod(argv[5]);taper=stod(argv[6]);kernel=stoi(argv[7]);check(0<=kernel&&kernel<=5);
    check(lag>=0 && lag<=1 && (taper==0 || taper==.125));
    Run trial(stoi(argv[1]),stoi(argv[2]),stod(argv[4]),5.,stod(argv[8]));
    trial.run(res);
}
