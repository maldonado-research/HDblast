// Prescribed paths only. Integrate the velocity analytically along each chord.
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
constexpr double pi=3.14159265358979323846, mu=.28611890789888017;
constexpr double C=.303*.303/(2*pi*pi*pi);

struct Node {double s,y,z,a,A=0,B=0;};
inline Node interpolate(const Node& p,const Node& q,double t){
    double d=q.a-p.a, y=(q.y-p.y)*t/2,z=(q.z-p.z)*t/2;
    double a=p.a+t*d, am=(p.a+a)/2, eps=t*d/(2*am);
    double e=eps*eps,r=1./3+e/5, w=(q.s-p.s)*t/am;
    return {p.s+t*(q.s-p.s),p.y+2*y,p.z+2*z,a,
            p.A+w*((p.y+y)*(1+e*r)-y*eps*r),
            p.B+w*((p.z+z)*(1+e*r)-z*eps*r)};
}

struct Point {double x,y,z,w;};
inline Point point(double U,double V,double a,double r,double h,double k){
    // Basis in which the long wave points along x.
    double x=r*U+h*V, y=k*V, z=mu*a;
    return {x,y,z,sqrt(x*x+y*y+z*z)};
}

inline double velocity(const Point& p,const Point& q) {
    double dx=q.x-p.x, dy=q.y-p.y, dz=q.z-p.z;
    double sx=q.x+p.x, sy=q.y+p.y, sz=q.z+p.z, S=q.w+p.w;
    double u=(dx*dx+dy*dy+dz*dz)/(S*S);
    double c;
    if(u<.001) c=1./3+u*(1./5+u*(1./7+u/9));
    else { double t=sqrt(u); c=(atanh(t)/t-1)/u; }
    return (sx+c*(u*sx-dx*(dx*sx+dy*sy+dz*sz)/(S*S)))/S;
}

int main(){
    int n,l,m,sub;
    cin>>n>>l>>m>>sub;
    vector<Node> path;
    Node p{};
    for(int i=0;i<n;i++){
        Node q{};cin>>q.s>>q.y>>q.z>>q.a;
        if(!i)path.push_back(q);
        else for(int j=1;j<=sub;j++){
            auto z=interpolate(p,q,double(j)/sub);
            path.push_back(z);
        }
        p=path.back();
    }
    vector<double> nodes(l),weights(l);
    for(int i=0;i<l;i++)cin>>nodes[i]>>weights[i];
    double birth=0,work=0,count=0,D=0;
    for(int cell=0;cell<m;cell++){
        double v,r,h,k;cin>>v>>r>>h>>k;
        double bc=0,wc=0,nc=0,dc=0;
        for(size_t i=0;i+1<path.size();i++){
            for(int j=0;j<l;j++){
                auto b=interpolate(path[i],path[i+1],nodes[j]);
                double e1=r*b.y+h*b.z,e2=k*b.z;
                double sq=e1*e1+e2*e2;
                if(sq<.0045*.0045)continue;
                double dN=(path[i+1].s-path[i].s)*weights[j]*C*sq*exp(-pi*mu*mu*b.a*b.a/sqrt(sq))/b.a;
                nc+=dN;
                bc+=dN*mu*b.a*b.y*r*e1/sq;
                double A=b.A,w=0; Point p=point(0,0,b.a,r,h,k);
                for(size_t u=i+1;u<path.size();u++){
                    const auto& x=path[u];
                    auto q=point(x.A-b.A,x.B-b.B,x.a,r,h,k);
                    w+=(x.A-A)*velocity(p,q);
                    A=x.A;p=q;
                }
                wc+=dN*r*w;
                dc+=dN*p.w;
            }
        }
        birth+=v*bc;work+=v*wc;count+=v*nc;D+=v*dc;
    }
    cout<<setprecision(17)<<birth<<' '<<work<<' '<<count<<' '<<D<<'\n';
}
