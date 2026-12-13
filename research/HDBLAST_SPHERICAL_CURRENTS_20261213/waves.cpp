// Two positive-helicity modes, one rolling degree of freedom, local pair currents.
// Conventions and classical background follow the archived one-mode solver (DOI 10.5281/zenodo.25137494).
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
constexpr double eps=2.e-25,pi=3.14159265358979323846;
inline double sq(double x){return x*x;}
inline double fourth(double x){return sq(sq(x));}
inline double V(double phi){double r=phi/.0012;return .01272*r*r*(3-2*r);}
enum {A,H,PHI,U,MASS,X,Y,B,E,R3,R12,IMPULSE,FLUX};
using State=array<double,13>;
using Vec=array<double,2>;
inline double wave(const State& z,int k){int j=k==0?X:B;return .5*(sq(z[j])+sq(z[j+1]));}
struct Params {
    double rate,coupling,mu,a0,step,cut,stop;
    double harmonic;
    vector<double> t,j,node,weight,cosine;
    double incident(double s)const{
        double time=s/rate;
        if(time<t.front()-1e-14||time>t.back()+1e-14)throw runtime_error("incident range");
        auto k=clamp<ptrdiff_t>(upper_bound(t.begin(),t.end(),time)-t.begin(),1,t.size()-1);
        return j[k-1]+(time-t[k-1])/(t[k]-t[k-1])*(j[k]-j[k-1]);
    }
};

inline double norm2(Vec v){return sq(v[0])+sq(v[1]);}
inline double dot(Vec a,Vec b){return a[0]*b[0]+a[1]*b[1];}
struct Cohort{double x,y,z2,w;};
struct Cell{
    double weight;
    Vec h,k,pot{},reject{},stepJ{};
    vector<Cohort> pop;
    double D=0,M=0,count=0,created=0,work=0,workOld=0;
    Vec local(Vec f)const{return {h[0]*f[0]+k[0]*f[1],h[1]*f[0]+k[1]*f[1]};}
    Vec project(Vec v)const{return {weight*dot(v,h),weight*dot(v,k)};}
    // Momentum impulse and longitudinal work at the common kinetic midpoint.
    Vec loss(Vec v,double d,double a,const Params& p){
        double dx=d*v[0],dy=d*v[1],m2=sq(p.mu*a);
        double u=0,w=0;
        for(auto q:pop){
            double x=pot[0]-q.x,y=pot[1]-q.y,m=m2+q.z2;
            double inv=q.w/(sqrt(m+x*x+y*y)+sqrt(m+sq(x+dx)+sq(y+dy)));
            u+=(2*x+dx)*inv;w+=(2*y+dy)*inv;
        }
        workOld=(u*dx+w*dy);
        double size=sqrt(norm2(v)),charge=d*sq(.303)/(2*pi*pi*pi)*sq(size);
        if(size)charge*=exp(-pi*m2/size);
        if(charge>=p.cut){
            double cost=0;
            for(size_t j=0;j<p.node.size();j++)
                cost+=p.weight[j]*sqrt(m2+size*p.node[j]/pi+.25*sq(size*d));
            cost*=charge/(d*sq(size));
            u+=cost*v[0];w+=cost*v[1];
        }
        stepJ={u,w};
        return project(stepJ);
    }
    void commit(Vec v,double d,double a,const Params& p,Vec projected){
        double size=sqrt(norm2(v)),dx=d*v[0],dy=d*v[1],m2=sq(p.mu*a);
        double charge=d*sq(.303)/(2*pi*pi*pi)*sq(size);
        if(size)charge*=exp(-pi*m2/size);
        if(charge>=p.cut){
            for(size_t j=0;j<p.node.size();j++){
                double l2=size*p.node[j]/pi,c=p.cosine[j],perp=sqrt(l2)*c/size;
                double w=charge*p.weight[j];
                created+=w*sqrt(m2+l2);
                count+=w;
                // Store the impulse origin shifted by the birth momentum.
                pop.push_back({pot[0]+.5*dx+perp*v[1],pot[1]+.5*dy-perp*v[0],l2*(1-c*c),w});
            }
        }
        pot[0]+=dx;pot[1]+=dy;
        work+=d*dot(stepJ,v);
        Vec basis=local(projected);
        for(int n=0;n<2;n++)reject[n]+=d*(stepJ[n]-basis[n]);
    }
    void measure(double a,const Params& p){
        double m2=sq(p.mu*a);
        D=M=0;
        for(auto q:pop){
            double x=pot[0]-q.x,y=pot[1]-q.y;
            double o=sqrt(m2+q.z2+x*x+y*y);
            D+=q.w*o;M+=q.w/o;
        }
        M*=sq(p.mu)*a;
    }
};
struct System{
    Params p;
    State z{};
    vector<Cell> cells;
    double s=0,D=0,M=0,massWork=0,pairWork=0,birth=0,N=0;
    double balance=0,matter=0,stress=0,junction=0,shell=0,impulse=0,iter=0,projection=0;
    Vec work{},initial{},previous{},modal{};
    double alpha()const{return z[A]/p.a0;}
    double energy(const State& v)const{
        return V(v[PHI])+.5*sq(v[U])+eps*(wave(v,0)+wave(v,1)+D)/fourth(v[A]/p.a0);
    }
    State rhs(const State& v,double time)const{
        State k{};
        double a=v[A],h=v[H],u=v[U],al=a/p.a0;
        double j=p.incident(time),f=v[PHI]/.0012,q=1e6*v[PHI];
        double b=95*pow(q*q+.01,-.1)/(1+sq(q/69));
        double F=sq(j),R=sq(j-b*u);
        double r=eps*(wave(v,0)+wave(v,1)+D)/fourth(al);
        double tr=eps*al*M/fourth(al);
        double e=V(v[PHI])+.5*sq(u)+r;
        double carry=3*sq(u)+4*r-tr;
        double g3=p.coupling*v[X]*v[Y],g12=p.coupling*v[B]*v[E];
        double acc=2*b*j-b*b*u-6*.01272/.0012*f*(1-f);
        k[A]=a*h;k[PHI]=u;
        k[H]=1/sq(a)-2*v[MASS]/fourth(a)-(1+e)*carry-F-R;
        k[U]=acc-3*h*u-eps*(g3+g12)/fourth(al);
        k[MASS]=-2*fourth(a)*((1+e+h)*F-(1+e-h)*R);
        k[X]=p.harmonic/a*v[Y];k[Y]=(p.coupling*u-p.harmonic/a)*v[X];
        k[B]=12/a*v[E];k[E]=(p.coupling*u-12/a)*v[B];
        k[R3]=u*g3;k[R12]=u*g12;
        k[IMPULSE]=al*al*al*acc;
        k[FLUX]=F-R-h*carry;
        for(auto& x:k)x/=p.rate;
        return k;
    }
    State add(const State& k,double dt)const{
        State a=z;
        for(size_t j=0;j<a.size();j++)a[j]+=dt*k[j];
        return a;
    }
    void drift(double dt){
        auto k=rhs(z,s);
        auto l=rhs(add(k,.5*dt),s+.5*dt);
        auto m=rhs(add(l,.5*dt),s+.5*dt);
        auto n=rhs(add(m,dt),s+dt);
        for(size_t j=0;j<z.size();j++)z[j]+=dt*(k[j]+2*l[j]+2*m[j]+n[j])/6;
        s+=dt;
    }

    double Jsq=0,residual=0,rejectedImpulse=0,source=0,negativeWork=0;
    int iterations=0;
    void kinetic(double h){
        double a=alpha(),d=h/a;
        Vec old={z[Y],z[E]},v{},curr{};
        for(int k=0;k<2;k++)v[k]=old[k]-.5*d*previous[k];
        for(int i=0;i<40;i++){
            curr={};
            for(auto& c:cells){
                Vec j=c.loss(c.local(v),d,a,p);
                curr[0]+=j[0];curr[1]+=j[1];
            }
            Vec next={old[0]-.5*d*curr[0],old[1]-.5*d*curr[1]};
            double err=max(abs(next[0]-v[0]),abs(next[1]-v[1]));
            if(err<=8.e-16){
                iterations=max(iterations,i+1);
                iter=max(iter,err);
                Jsq=residual=rejectedImpulse=0;
                for(auto& c:cells){
                    c.commit(c.local(v),d,a,p,curr);
                    Vec local=c.local(curr);
                    Jsq+=c.weight*norm2(c.stepJ);
                    residual+=c.weight*(sq(c.stepJ[0]-local[0])+sq(c.stepJ[1]-local[1]));
                    rejectedImpulse+=c.weight*norm2(c.reject);
                    negativeWork+=c.weight*max(0.,-c.workOld);
                }
                stress=max(stress,abs(Jsq-norm2(curr)-residual)/(1e-22+Jsq));
                for(int k=0;k<2;k++)work[k]+=d*v[k]*curr[k];
                previous=curr;
                z[Y]=old[0]-d*curr[0];z[E]=old[1]-d*curr[1];
                return;
            }
            v=next;
        }
        throw runtime_error("midpoint iteration");
    }
    void advance(double dt){
        double a0=alpha(),m0=M,nbirth=birth;
        drift(.5*dt);
        kinetic(dt);
        drift(.5*dt);
        D=M=pairWork=birth=N=0;
        double a=alpha();
        for(auto& c:cells){
            c.measure(a,p);
            D+=c.weight*c.D;M+=c.weight*c.M;N+=.5*c.weight*c.count;
            birth+=c.weight*c.created;pairWork+=c.weight*c.work;
        }
        source=(birth-nbirth)/dt;
        massWork+=.5*(M+m0)*(a-a0);
        double e=energy(z);
        double scale=1+D+wave(z,0)+wave(z,1);
        double g=0;
        for(int k=0;k<2;k++){
            double W=wave(z,k);
            modal[k]=max(modal[k],abs(W-initial[k]-z[R3+k]+work[k])/
                        (1+W+abs(z[R3+k])+abs(work[k])));
            if(k||p.harmonic!=0)g+=(.5*sq(z[k?B:X])-initial[k])/(k?12:p.harmonic);
        }
        balance=max(balance,abs(wave(z,0)+wave(z,1)+D-initial[0]-initial[1]-z[R3]-z[R12]-massWork)/scale);
        matter=max(matter,abs(D-pairWork-massWork)/(1+D));
        projection=max(projection,abs(pairWork-work[0]-work[1])/(1+abs(pairWork)));

        junction=max(junction,abs(sq(z[H])+1/sq(z[A])-e*(2+e)-z[MASS]/fourth(z[A])));
        shell=max(shell,abs(e-eps*(initial[0]+initial[1])-z[FLUX]));
        impulse=max(impulse,abs(a*a*a*z[U]+p.a0*p.coupling*eps*g-z[IMPULSE]));
    }

    void emit()const{
        double a=alpha();
        cout<<s<<' '<<s/p.rate;
        for(double x:z)cout<<' '<<x;
        cout<<' '<<wave(z,0)<<' '<<wave(z,1)<<' '<<D<<' '<<a*M<<' '<<N<<' '<<birth
            <<' '<<pairWork<<' '<<massWork<<' '<<work[0]<<' '<<work[1]
            <<' '<<previous[0]<<' '<<previous[1]<<' '<<energy(z)<<' '<<a
            <<' '<<Jsq<<' '<<residual<<' '<<rejectedImpulse<<' '<<source<<' '<<negativeWork<<'\n';
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(17);
    System m;auto& p=m.p;
    int nt,nl,nc;
    cin>>p.rate>>p.coupling>>p.mu>>p.a0>>p.step>>p.cut>>p.stop>>p.harmonic;
    for(int i=0;i<9;i++)cin>>m.z[i];
    cin>>nt>>nl>>nc;
    if(!cin||nt<2||nl<=0||nc<1||p.step<=0||p.cut<=0)return 2;
    p.t.resize(nt);p.j.resize(nt);p.node.resize(nl);p.weight.resize(nl);p.cosine.resize(nl);m.cells.resize(nc);
    for(int i=0;i<nt;i++)cin>>p.t[i]>>p.j[i];
    for(int i=0;i<nl;i++)cin>>p.node[i]>>p.weight[i]>>p.cosine[i];
    for(auto& c:m.cells)cin>>c.weight>>c.h[0]>>c.h[1]>>c.k[0]>>c.k[1];
    if(!cin)return 3;
    m.initial={wave(m.z,0),wave(m.z,1)};
    m.emit();
    while(m.s<p.stop){
        double goal=min(p.stop,m.s+p.step);
        m.advance(goal-m.s);m.s=goal;
        m.emit();
    }
    cerr<<setprecision(17)<<m.balance<<' '<<m.matter<<' '<<m.projection<<' '<<m.stress<<' '
        <<m.junction<<' '<<m.shell<<' '<<m.impulse<<' '<<m.modal[0]<<' '<<m.modal[1]<<' '<<m.iter
        <<' '<<m.iterations<<'\n';
}
