// Restart with a larger field space on a prescribed smooth background.
// The slots are +3, +12, +14, gradient 1, +16, -14, gradient 2.
#include <array>
#include <cmath>
#include <vector>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <algorithm>
using namespace std;
constexpr double pi=3.14159265358979323846;
using Local=array<double,3>;
using Mode=array<double,7>;
inline double sq(double x){return x*x;}
inline double dot(Local a,Local b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline Local shift(Local a,double t,Local b){
    return {a[0]+t*b[0],a[1]+t*b[1],a[2]+t*b[2]};
}
struct Group{Local init;double num;};
struct Point{
    double w;
    array<Local,7> f;
    Local pos{},j{};
    vector<Group> matter;
    Local field(Mode y)const{
        Local a{};
        for(int k=0;k<7;k++)a=shift(a,y[k],f[k]);
        return a;
    }
    double rate(Local v,double dt,double mass)const{
        double r=dot(v,v);
        return r?dt*sq(.303)/(2*pi*pi*pi)*r*exp(-pi*sq(mass)/sqrt(r)):0;
    }
    void estimate(Mode v,double dt,double mass,Mode& curr){
        Local a=field(v);
        j={};
        for(const auto& q:matter){
            Local b=shift(pos,-1.,q.init),c=shift(b,dt,a);
            double h=q.num/(sqrt(dot(b,b)+sq(mass))+sqrt(dot(c,c)+sq(mass)));
            j=shift(j,h,shift(b,1.,c));
        }
        double num=rate(a,dt,mass);
        if(num>=1e-35)j=shift(j,num*sqrt(sq(mass)+.25*sq(dt)*dot(a,a))/(dt*dot(a,a)),a);
        for(int k=0;k<7;k++)curr[k]+=w*dot(f[k],j);
    }
    void accept(Mode v,double dt,double mass){
        Local a=field(v);
        double num=rate(a,dt,mass);
        if(num>=1e-35)matter.push_back({shift(pos,.5*dt,a),num});
        pos=shift(pos,dt,a);
    }
    double energy(double mass)const{
        double d=0;
        for(const auto& q:matter){
            Local b=shift(pos,-1.,q.init);
            d+=q.num*sqrt(sq(mass)+dot(b,b));
        }
        return w*d;
    }
};
struct Restart{
    Mode c{},x{},y{},r{},work{},start{},current{};
    vector<Point> pts;
    double defect=0,mismatch=0,modal=0,matter=0,massWork=0;
    double W(int k)const{return .5*(sq(x[k])+sq(y[k]));}
    void drift(double h,double g){
        for(int k=0;k<7;k++){
            double w=W(k),u=(g-c[k])*c[k];

            double m=sqrt(abs(u));
            double p=u<0?cos(h*m):cosh(h*m),q=m?(u<0?sin(h*m):sinh(h*m))/m:h;
            double a=p*x[k]+q*c[k]*y[k];
            y[k]=p*y[k]+q*(g-c[k])*x[k];
            x[k]=a;
            r[k]+=W(k)-w;
        }
    }
    void advance(double dt,double g,double mass){
        drift(.5*dt,g);
        Mode v{},j{};
        for(int k=0;k<7;k++)v[k]=y[k]-.5*dt*current[k];
        for(int t=0;t<20;t++){
            j={};
            for(auto& p:pts)p.estimate(v,dt,mass,j);
            Mode next{};
            double err=0;
            for(int k=0;k<7;k++){
                next[k]=y[k]-.5*dt*j[k];err=max(err,abs(next[k]-v[k]));
            }
            if(err<=5e-16)break;
            if(t==19)throw runtime_error("midpoint");
            v=next;
        }
        double local=0,bulk=0,before=0;
        matter=0;
        for(auto& p:pts){
            local+=dt*p.w*dot(p.field(v),p.j);
            before+=p.energy(mass);
            p.accept(v,dt,mass);
            matter+=p.energy(mass);
        }
        massWork+=before-last;
        last=matter;
        for(int k=0;k<7;k++){
            y[k]-=dt*j[k];
            work[k]+=dt*j[k]*v[k];bulk+=dt*j[k]*v[k];
        }
        current=j;
        drift(.5*dt,g);
        defect=max(defect,abs(local-bulk));
        double tot=0;
        for(int k=0;k<7;k++){
            modal=max(modal,abs(W(k)-start[k]-r[k]+work[k]));
            tot+=work[k];
        }
        mismatch=max(mismatch,abs(matter-tot-massWork));
    }
    double last=0;
    void out(double s)const{
        cout<<s;
        for(auto a:{x,y,work,r,current})for(double z:a)cout<<' '<<z;
        cout<<' '<<matter<<' '<<massWork<<'\n';
    }
};
int main(){
    ios::sync_with_stdio(false);cin.tie(nullptr);cout<<setprecision(17);
    int n,steps;
    Restart a;double first;
    cin>>n>>steps>>first;
    for(auto& row:{&a.c,&a.x,&a.y})for(double& v:*row)cin>>v;
    for(int k=0;k<7;k++)a.start[k]=a.W(k);
    a.pts.resize(n);
    for(auto& p:a.pts){
        cin>>p.w;
        for(auto& v:p.f)for(auto& h:v)cin>>h;
    }
    a.out(first);
    for(int i=0;i<steps;i++){
        double s,d,g,m;
        cin>>s>>d>>g>>m;
        if(!cin)return 1;
        a.advance(d,g,m);a.out(s);
    }
    cerr<<setprecision(17)<<a.defect<<' '<<a.modal<<' '<<a.mismatch<<'\n';
}
