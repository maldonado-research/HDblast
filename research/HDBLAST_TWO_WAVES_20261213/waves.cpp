// Two positive-helicity modes, one rolling degree of freedom, local pair currents.
// Conventions and classical background follow the archived Cloud 8 solver.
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
    int beyond;
    vector<double> t,j,node,weight;
    double incident(double s)const{
        double time=s/rate;
        if(time<t.front()-1e-14||time>t.back()+1e-14)throw runtime_error("incident range");
        auto k=clamp<ptrdiff_t>(upper_bound(t.begin(),t.end(),time)-t.begin(),1,t.size()-1);
        return j[k-1]+(time-t[k-1])/(t[k]-t[k-1])*(j[k]-j[k-1]);
    }
};
struct Cohort{double born,l2,w;};
struct Row{double pos,y,a;};
struct Cell{
    double w;
    Vec h;
    double pot=0,D=0,M=0,J=0,Jb=0,N=0,PL=0,PT=0,created=0,work=0;
    int direction=0,passed=0;
    double first=0,rev=0;
    vector<Cohort> pop;
    vector<Row> history;
    vector<vector<Row>> past;
    void reverse_branch(double s){
        if(!passed)rev=s;
        ++passed;
        if(direction<0)reverse(history.begin(),history.end());
        if(!history.empty())past.push_back(move(history));
        history.clear();
        direction*=-1;
    }
    double field(const Vec& y)const{return h[0]*y[0]+h[1]*y[1];}
    // Each previous monotone passage contributes 1-2P to the remaining vacancy factor.
    double factor(double b,double l,double mu)const{
        double product=1;
        for(auto& branch:past){
            if(branch.size()<2 || b<branch.front().pos || b>branch.back().pos)continue;
            auto it=lower_bound(branch.begin()+1,branch.end(),b,[](const Row& r,double x){return r.pos<x;});
            auto lo=it-1;
            double t=(b-lo->pos)/(it->pos-lo->pos);
            double y=lo->y+t*(it->y-lo->y),a=lo->a+t*(it->a-lo->a);
            product*=1-2*exp(-pi*(sq(mu*a)+l)/y);
        }
        return product;
    }
    double source(double v,double a,const Params& p)const{
        if(v==0)return 0;
        return sq(.303)/(2*pi*pi*pi)*sq(v)*exp(-pi*sq(p.mu*a)/abs(v));
    }
    void evaluate(double a,double v,const Params& p){
        D=J=PL=PT=N=M=Jb=0;
        double m2=sq(p.mu*a),r=0;
        for(auto q:pop){
            double b=pot-q.born,o=sqrt(sq(b)+q.l2+m2),u=q.w/o;
            D+=q.w*o;J+=b*u;PL+=sq(b)*u;PT+=.5*q.l2*u;r+=u;N+=.5*q.w;
        }
        M=r*sq(p.mu)*a;
        if(v!=0){
            double val=0;
            for(size_t k=0;k<p.node.size();k++){
                double l=abs(v)*p.node[k]/pi;
                val+=p.weight[k]*factor(pot,l,p.mu)*sqrt(l+m2);
            }
            Jb=source(v,a,p)*val/v;
        }
    }
    // Discrete energy gradient for the old cohorts and midpoint births for the new.
    double loss(double v,double d,double a,const Params& p,bool commit,double s){
        double b=pot+d*v,m2=sq(p.mu*a),current=0;
        for(auto q:pop){
            double u=pot-q.born,t=b-q.born,r=m2+q.l2;
            current+=q.w*(u+t)/(sqrt(r+u*u)+sqrt(r+t*t));
        }
        double count=d*source(v,a,p),amount=d*current;
        if(count>=p.cut){
            double mid=pot+.5*d*v;
            if(commit){
                if(!direction){direction=v>0?1:-1;first=s;}
                if(p.beyond>0){
                    if(v*direction<=0 || (!history.empty() && direction*(mid-history.back().pos)<=0))throw runtime_error("incoming labels");
                    history.push_back({mid,abs(v),a});
                }
            }
            for(size_t k=0;k<p.node.size();k++){
                double l=abs(v)*p.node[k]/pi;
                double w=count*p.weight[k]*factor(mid,l,p.mu);
                if(w<0)throw runtime_error("invalid increment");
                amount+=w*sqrt(m2+l+sq(.5*d*v))/v;
                if(commit){
                    created+=w*sqrt(m2+l);
                    pop.push_back({mid,l,w});
                }
            }
        }
        if(commit){pot=b;work+=amount*v;}
        return amount;
    }
};
struct System{
    Params p;
    State z{};
    vector<Cell> cells;
    double s=0,D=0,M=0,massWork=0,pairWork=0,birth=0,PL=0,PT=0,N=0;
    double balance=0,matter=0,stress=0,junction=0,shell=0,impulse=0,iter=0,projection=0;
    Vec work{},initial{},previous{},J{},Jb{},modal{};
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
        k[X]=3/a*v[Y];k[Y]=(p.coupling*u-3/a)*v[X];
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
    void kinetic(double h){
        double a=alpha(),d=h/a;
        Vec old={z[Y],z[E]},v{},total{};
        for(int k=0;k<2;k++)v[k]=old[k]-.5*d*previous[k];
        for(int i=0;i<20;i++){
            total={};
            for(auto& c:cells){
                double loss=c.loss(c.field(v),d,a,p,false,s);
                for(int k=0;k<2;k++)total[k]+=c.w*c.h[k]*loss;
            }
            double err=0;
            Vec next{};
            for(int k=0;k<2;k++){
                next[k]=old[k]-.5*total[k];
                err=max(err,abs(next[k]-v[k])/(1+abs(v[k])));
            }
            if(err<=1.5e-16){
                iter=max(iter,err);
                for(auto& c:cells)c.loss(c.field(v),d,a,p,true,s);
                for(int k=0;k<2;k++){work[k]+=v[k]*total[k];previous[k]=total[k]/d;}
                z[Y]=old[0]-total[0];z[E]=old[1]-total[1];
                return;
            }
            if(i==19)throw runtime_error("midpoint iteration");
            v=next;
        }
    }
    void advance(double dt){
        double a0=alpha(),m0=M;
        drift(.5*dt);
        kinetic(dt);
        drift(.5*dt);
        D=M=pairWork=birth=PL=PT=N=0;
        J=Jb={};
        double a=alpha();
        for(auto& c:cells){
            c.evaluate(a,c.field({z[Y],z[E]}),p);
            D+=c.w*c.D;M+=c.w*c.M;N+=c.w*c.N;PL+=c.w*c.PL;PT+=c.w*c.PT;
            birth+=c.w*c.created;pairWork+=c.w*c.work;
            for(int k=0;k<2;k++){J[k]+=c.w*c.h[k]*c.J;Jb[k]+=c.w*c.h[k]*c.Jb;}
        }
        massWork+=.5*(M+m0)*(a-a0);
        double e=energy(z);
        double scale=1+D+wave(z,0)+wave(z,1);
        double g=0;
        for(int k=0;k<2;k++){
            double W=wave(z,k);
            modal[k]=max(modal[k],abs(W-initial[k]-z[R3+k]+work[k])/
                        (1+W+abs(z[R3+k])+abs(work[k])));
            g+=(.5*sq(z[k?B:X])-initial[k])/(k?12:3);
        }
        balance=max(balance,abs(wave(z,0)+wave(z,1)+D-initial[0]-initial[1]-z[R3]-z[R12]-massWork)/scale);
        matter=max(matter,abs(D-pairWork-massWork)/(1+D));
        projection=max(projection,abs(pairWork-work[0]-work[1])/(1+abs(pairWork)));
        stress=max(stress,abs(D-PL-2*PT-a*M)/(1+D));
        junction=max(junction,abs(sq(z[H])+1/sq(z[A])-e*(2+e)-z[MASS]/fourth(z[A])));
        shell=max(shell,abs(e-eps*(initial[0]+initial[1])-z[FLUX]));
        impulse=max(impulse,abs(a*a*a*z[U]+p.a0*p.coupling*eps*g-z[IMPULSE]));
    }
    void emit() const{
        auto f=rhs(z,s);
        double a=alpha(),j3=J[0]+Jb[0],j12=J[1]+Jb[1];
        cout<<s<<' '<<s/p.rate;
        for(double x:z)cout<<' '<<x;
        cout<<' '<<wave(z,0)<<' '<<wave(z,1)<<' '<<D<<' '<<PL<<' '<<PT<<' '<<a*M
            <<' '<<N<<' '<<birth<<' '<<pairWork<<' '<<massWork<<' '<<work[0]<<' '<<work[1]
            <<' '<<J[0]<<' '<<J[1]<<' '<<Jb[0]<<' '<<Jb[1]
            <<' '<<(f[Y]-j3/a-2*z[Y]*z[H]/p.rate)/sq(a)
            <<' '<<(f[E]-j12/a-2*z[E]*z[H]/p.rate)/sq(a)
            <<' '<<energy(z)<<' '<<a<<' '<<f[U];
        for(const auto& c:cells)cout<<' '<<c.pot<<' '<<c.D<<' '<<c.J<<' '<<c.Jb;
        cout<<'\n';
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(17);
    System m;auto& p=m.p;
    int nt,nl,nc;
    cin>>p.rate>>p.coupling>>p.mu>>p.a0>>p.step>>p.cut>>p.stop>>p.beyond;
    for(int i=0;i<9;i++)cin>>m.z[i];
    cin>>nt>>nl>>nc;
    if(!cin||nt<2||nl<=0||nc<1||p.step<=0||p.cut<=0)return 2;
    p.t.resize(nt);p.j.resize(nt);p.node.resize(nl);p.weight.resize(nl);m.cells.resize(nc);
    for(int i=0;i<nt;i++)cin>>p.t[i]>>p.j[i];
    for(int i=0;i<nl;i++)cin>>p.node[i]>>p.weight[i];
    for(auto& c:m.cells)cin>>c.w>>c.h[0]>>c.h[1];
    if(!cin)return 3;
    m.initial={wave(m.z,0),wave(m.z,1)};
    m.emit();
    bool done=false;
    while(!done && m.s<p.stop){
        double goal=min(p.stop,m.s+p.step);
        m.advance(goal-m.s);m.s=goal;
        m.emit();
        if(m.z[U]<=0 && m.s>1000)break;
        for(auto& c:m.cells){
            if(!c.direction)continue;
            double val=c.field({m.z[Y],m.z[E]});
            if(c.direction*val<=0){
                if(c.passed<abs(p.beyond))c.reverse_branch(m.s);
                else done=true;
            }
        }
    }
    cerr<<setprecision(17)<<m.balance<<' '<<m.matter<<' '<<m.projection<<' '<<m.stress<<' '
        <<m.junction<<' '<<m.shell<<' '<<m.impulse<<' '<<m.modal[0]<<' '<<m.modal[1]<<' '<<m.iter;
    for(auto& c:m.cells)cerr<<' '<<c.first<<' '<<c.rev<<' '<<c.pop.size();
    cerr<<'\n';
}
