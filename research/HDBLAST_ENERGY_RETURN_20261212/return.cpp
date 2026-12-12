// A fixed incident history supplies the classical shell. Charged cohorts retain
// their creation potential, transverse momentum and particle count.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double eps=2.e-25,pi=3.14159265358979323846;
enum {A,H,PHI,U,MASS,X,Y,X2,Y2,ROLL,DEBIT};
using State=array<double,11>;
inline double sq(double x){return x*x;}
inline double fourth(double x){return sq(sq(x));}
inline double wave(const State& z){return .5*(sq(z[X])+sq(z[X2])+sq(z[Y])+sq(z[Y2]));}
inline double V(double phi){double r=phi/.0012;return .01272*r*r*(3-2*r);}
struct Params {
    double rate,B,mu,source,a0,reserve,t0,step,cut;
    vector<double> t,j,point,weight;
    double incident(double s)const{
        double time=t0+s/rate;
        if(time<t.front()-1e-14||time>t.back()+1e-14)throw runtime_error("incident range");
        auto k=clamp<ptrdiff_t>(upper_bound(t.begin(),t.end(),time)-t.begin(),1,t.size()-1);
        return j[k-1]+(time-t[k-1])/(t[k]-t[k-1])*(j[k]-j[k-1]);
    }
};
struct Cohort{double born,l2,w;};
struct Matter{
    double number=0,D=0,J=0,pl=0,pt=0,M=0;
};
struct Model {
    Params p;
    vector<Cohort> pop;
    State z{};
    Matter mat{};
    double s=0,pot=0,trace=0,creation=0,conduction=0,initial=0;
    double balance=0,particle_err=0,junction=0,trace_err=0,implicit_err=0;
    double initialD=0,oldD=0,oldJ=0,first_production=0;
    size_t original=0;
    int rule=0;
    vector<double> pos,field;
    // Dephased occupation change for a second passage. The old source
    // is reconstructed along the incoming branch at fixed canonical label.
    double factor(double Anew, double l2)const{
        if(rule!=2 || Anew<pos.front() || Anew>pos.back())return 1.;
        size_t i=clamp<size_t>(upper_bound(pos.begin(),pos.end(),Anew)-pos.begin(),1,pos.size()-1);
        double t=(Anew-pos[i-1])/(pos[i]-pos[i-1]);
        double y=field[i-1]+t*(field[i]-field[i-1]);
        return 1.-2.*exp(-pi*(sq(p.mu)+l2)/y);
    }
    double Jb=0,last_current=0;
    int count=0;
    double alpha()const{return z[A]/p.a0;}
    double energy_rate(double y,double a)const {
        // Total weight rate for both members of each pair, per ds/alpha.
        if(y>=0||rule==0)return 0.;
        return p.source*sq(y)*exp(pi*sq(p.mu*a)/y);
    }
    State rhs(const State& v,double S)const{
        const double a=v[A],u=v[U],h=v[H],n=3/a,c=p.B*u;
        State r{};
        double al=a/p.a0;
        double j=p.incident(S),q=1e6*v[PHI],f=v[PHI]/.0012;
        double b=95*pow(q*q+.01,-.1)/(1+sq(q/69));
        double F=sq(j),R=sq(j-b*u);
        double rad=eps*(wave(v)+p.reserve+mat.D)/fourth(al);
        double tr=eps*al*mat.M/fourth(al);
        double e=V(v[PHI])+.5*u*u+rad;
        double g=p.B*(v[X]*v[Y]+v[X2]*v[Y2]);
        r[A]=a*h;
        r[H]=1/sq(a)-2*v[MASS]/fourth(a)-(1+e)*(3*sq(u)+4*rad-tr)-F-R;
        r[PHI]=u;
        r[U]=2*b*j-(b*b+3*h)*u-6*.01272/.0012*f*(1-f)-eps*g/fourth(al);
        r[MASS]=-2*fourth(a)*((1+e+h)*F-(1+e-h)*R);
        r[X]=n*v[Y];r[X2]=n*v[Y2];
        r[Y]=(c-n)*v[X];r[Y2]=(c-n)*v[X2];
        r[ROLL]=u*g;r[DEBIT]=-g/fourth(al);
        for(auto& x:r)x/=p.rate;
        return r;
    }
    State add(const State& k,double dt)const{
        State w=z;
        for(size_t i=0;i<w.size();i++)w[i]+=k[i]*dt;
        return w;
    }
    void drift(double dt){
        auto k=rhs(z,s);
        auto l=rhs(add(k,.5*dt),s+.5*dt);
        auto m=rhs(add(l,.5*dt),s+.5*dt);
        auto n=rhs(add(m,dt),s+dt);
        for(size_t i=0;i<z.size();i++)z[i]+=dt*(k[i]+2*l[i]+2*m[i]+n[i])/6;
        s+=dt;
    }
    Matter moments(double al) {
        Matter f;
        size_t index=0;
        for(auto h:pop){
            const double b=pot-h.born,w=sqrt(sq(p.mu*al)+h.l2+b*b);
            const double fac=h.w/w;
            f.number+=h.w;f.D+=h.w*w;f.J+=fac*b;
            f.pl+=fac*b*b;f.pt+=fac*h.l2*.5;
            f.M+=fac*sq(p.mu)*al;
            if(++index==original){oldD=f.D;oldJ=f.J;}
        }
        f.number*=.5;
        return f;
    }
    // At fixed alpha, use the discrete gradient of each older cohort's energy.
    // Newly created particles are accelerated over half a step.
    void kinetic(double dt){
        double a=alpha(),d=dt/a,old=z[Y],v=old-.5*d*last_current;
        double m2=sq(p.mu*a),future=0,nb=0,spent=0,force=0,error=0;
        vector<double> weight(p.point.size());
        for(int iter=0;iter<8;iter++){
            future=pot+d*v;
            force=0;
            for(auto h:pop){
                const double u=pot-h.born,b=future-h.born,r2=m2+h.l2;
                force+=h.w*(u+b)/(sqrt(r2+u*u)+sqrt(r2+b*b));
            }
            nb=d*energy_rate(v,a);
            if(nb<p.cut)nb=0;
            double base=0,final_cost=0;
            if(nb>0){
                for(size_t i=0;i<p.point.size();++i){
                    double l2=-v*p.point[i]/pi;
                    double val=m2+l2;
                    weight[i]=p.weight[i]*factor(pot+.5*d*v,l2);
                    base+=weight[i]*sqrt(val);
                    final_cost+=weight[i]*sqrt(val+sq(.5*d*v));
                }
            }
            spent=nb*base;
            double loss=d*force+(nb>0?nb*final_cost/v:0.);
            error=old-.5*loss-v;
            if(abs(error)<1e-17+abs(v)*2e-15) {
                implicit_err=max(implicit_err,abs(error));
                last_current=loss/d;
                z[Y]=old-loss;
                break;
            }
            if(iter==7)throw runtime_error("midpoint iteration");
            v+=error;
        }
        if(nb>0){
            if(pop.size()==original)first_production=s;
            for(size_t i=0;i<p.point.size();i++)
                pop.push_back({pot+.5*d*v,-v*p.point[i]/pi,nb*weight[i]});
        }
        creation+=spent;
        conduction+=.5*(sq(old)-sq(z[Y]))-spent;
        pot=future;
    }
    double sourceJ(double y,double a)const {
        if(y>=0 || rule==0)return 0;
        double sum=0;
        for(size_t i=0;i<p.weight.size();i++)sum+=p.weight[i]*factor(pot,-y*p.point[i]/pi)*sqrt(sq(p.mu*a)-y*p.point[i]/pi);
        return energy_rate(y,a)*sum/y;
    }
    void advance(double ds){
        double a0=alpha(),M0=mat.M;
        drift(.5*ds);
        kinetic(ds);
        drift(.5*ds);
        double a=alpha();
        mat=moments(a);
        trace+=.5*(M0+mat.M)*(a-a0);
        Jb=sourceJ(z[Y],a);
        double D=mat.D;
        {
            double e=V(z[PHI])+.5*sq(z[U])+eps*(wave(z)+p.reserve+D)/fourth(a);
            junction=max(junction,abs(sq(z[H])+1/sq(z[A])-e*(2+e)-z[MASS]/fourth(z[A])));
        }
        balance=max(balance,abs(wave(z)+D-initial-z[ROLL]-trace));
        particle_err=max(particle_err,abs(D-initialD-creation-conduction-trace));
        trace_err=max(trace_err,abs(D-mat.pl-2*mat.pt-a*mat.M));
        ++count;
    }
    void emit(){
        auto k=rhs(z,s);
        cout<<s<<' '<<p.t0+s/p.rate<<' '<<z[A]<<' '<<z[H]<<' '<<z[PHI]<<' '<<z[U]<<' '
            <<z[X]<<' '<<z[Y]<<' '<<z[X2]<<' '<<z[Y2]<<' '<<pot<<' '<<wave(z)<<' '
            <<mat.D<<' '<<mat.number<<' '<<mat.J<<' '<<Jb<<' '<<mat.pl<<' '<<mat.pt<<' '
            <<alpha()*mat.M<<' '<<creation<<' '<<conduction<<' '<<z[ROLL]<<' '<<trace<<' '
            <<z[DEBIT]<<' '<<k[Y]<<' '<<z[Y]/sq(alpha())<<' '
            <<(k[Y]-(mat.J+Jb)/alpha()-2*z[Y]*z[H]/p.rate)/sq(alpha())<<' '<<oldD<<' '<<oldJ<<'\n';
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);
    cout<<setprecision(17);
    Model m;auto& p=m.p;int nt,nl;double stop;
    cin>>p.rate>>p.B>>p.mu>>p.source>>p.a0>>p.reserve>>p.t0>>p.step>>p.cut>>stop;
    for(int i=0;i<9;i++)cin>>m.z[i];
    cin>>nt>>nl;
    p.t.resize(nt);p.j.resize(nt);p.point.resize(nl);p.weight.resize(nl);
    for(int i=0;i<nt;i++)cin>>p.t[i]>>p.j[i];
    for(int i=0;i<nl;i++)cin>>p.point[i]>>p.weight[i];
    if(!cin||nt<2||nl<=0||p.step<=0)return 2;
    int nb;
    cin>>m.rule>>m.pot>>nb;
    for(int k=0;k<nb;k++){
        double b,y,w;
        cin>>b>>y>>w;
        m.pos.push_back(b);m.field.push_back(y);
        for(int i=0;i<nl;i++)m.pop.push_back({b,y*p.point[i]/pi,w*p.weight[i]});
    }
    if(!cin || nb<=0 || m.rule<0 || m.rule>2)return 3;
    m.original=m.pop.size();
    m.mat=m.moments(m.alpha());
    m.initialD=m.mat.D;m.initial=wave(m.z)+m.initialD;
    m.last_current=m.mat.J;
    m.emit();
    while(m.s+p.step<=stop){
        m.advance(p.step);
        m.emit();
        if(m.z[Y]>=0) break;
    }
    cerr<<setprecision(17)<<m.balance<<' '<<m.particle_err<<' '<<m.junction<<' '<<m.trace_err<<' '
        <<m.implicit_err<<' '<<m.count<<' '<<m.pop.size()<<' '<<m.first_production<<'\n';
}
