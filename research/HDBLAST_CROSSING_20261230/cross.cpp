// Gravitating return cones. Extension of HDBLAST_BACKSCATTER_20261230/cone.cpp.
// c++ -std=c++17 -O3 cross.cpp -o cross && ./cross launch.csv 1032 .5 .5 .8 1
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
          fresh,incident,returned,hit,storedQ,freshQ,emittedN,receivedN,impulse,loadR,hitNormal,hit0,hit1,badMass,piCheck,nvar};
using State=array<double,nvar>;
double sq(double x){return x*x;}
double cube(double x){return x*x*x;}
double metric(double r,double m){return 1+sq(r)-m/sq(r);}
struct Ray {
    double r,p,t,l,N,Q,C;
    double q() const {return sq(l/(p*r));}
};
struct Point {double r,B,q;};
struct Slope {double r,p,t;};
struct Family {
    vector<Ray> x,pred;
    vector<Slope> a,g;
    vector<Point> nodes;
    int first=0;
    double f,mu;
    Family(int n,double share,double speed):x(n+1),pred(n+1),a(n+1),g(n+1),nodes(n+1),f(share),mu(speed){}
};
struct Obs {
    double k,m,C,ms,j,P,Ps,out,chargeGap,inGap,action,spacing,pi,rate,lag;
    double v[3],dv[3],back[3];
};
double dt,reflect,wall,force,shift;
int countSteps;
using Beams=vector<Family>;
Slope slope(const Ray& ray,double a,double m,double forceSum){
    double r=ray.r,q=ray.q();
    return {.5*a*(q-metric(r,m)),a*ray.p*(r+m/cube(r)-q/r+force*forceSum/sq(r)),
            a*ray.l/(ray.p*sq(r))};
}
State eval(const State& z, Beams& beams, bool predictor,int i,Obs& o){
    auto in=load(i,countSteps);
    double S=z[s],Y=z[y],E=z[Sigma],T=z[R],sig=1.125+z[rho];
    double A=sqrt(1+sq(S)+sq(Y)),b=A-2*S*E,pe=in.w*E;
    double ms=sq(S)*(sq(A)-sq(b)),X=b+Y,a=1/X,am=a*ms,m=ms;
    assert(S>0 && S<T && E>0 && b>abs(Y) && ms>0 && z[rho]>=0);
    double out=in.L,qr=in.q,normal=0,hitN=0,gapN=0,gapQ=0,pi=0;
    double minD=1e9,err=0;
    const int count=int(beams.size());
    int index[3];
    Point left[3];
    double mu[3],average=0;
    const double step=shift*clamp((i*dt-.05)/.045,0.,1.);
    double share[3];
    for(int k=0;k<count;k++){
        auto& family=beams[k];
        share[k]=family.f+reflect*step*((k==1)-(k==0));
        mu[k]=family.mu;
        assert(mu[k]>0 && mu[k]<=1);
        average+=share[k]*mu[k];
        auto& ray=predictor?family.pred:family.x;
        int j=family.first;
        while(j+1<i && ray[j+1].r<=S) ++j;
        bool crossed=j<i && ray[j].r<=S;
        double frac=0,back=0;
        Ray l=ray[j];
        o.v[k]=-1;
        o.dv[k]=0;
        left[k]={S,0,0};
        if(crossed){
            assert(j+3<i);
            auto& g=ray[j+1];
            frac=(S-l.r)/(g.r-l.r);
            assert(frac>=0 && frac<=1);
            auto mix=[&](double x,double y){return x+frac*(y-x);};
            l={S,mix(l.p,g.p),mix(l.t,g.t),mix(l.l,g.l),mix(l.N,g.N),mix(l.Q,g.Q),mix(l.C,g.C)};
            double d1=ray[j+2].r-g.r,d2=ray[j+3].r-ray[j+2].r;
            double D=(d1+(frac-1.5)*(d2-d1))/dt,q=l.q();
            double dv=.5*a*(X*X-q)/D,es=l.p*(X*X+q)/(2*X),speed=(X*X-q)/(X*X+q);
            assert(D>0 && dv>0 && speed>0 && speed<=1);
            o.v[k]=dt*(j+frac);
            o.dv[k]=dv;
            back=dv*l.N*es;
            out+=back;
            normal+=speed*back;
            qr+=dv*l.Q;
            hitN+=dv*l.N;
            left[k]={S,l.N*l.p/D,q};
        }
        o.back[k]=back;
        index[k]=j+int(crossed);
        for(int n=index[k];n<i;n++){
            const auto &r=ray[n];
            double D=1;
            if(n==0) assert(r.N==0);
            else D=((n+1==i?T:ray[n+1].r)-ray[n-1].r)/(2*dt);
            assert(D>0 && S<r.r && r.r<T && r.p>0);
            family.nodes[n]={r.r,r.N*r.p/D,r.q()};
        }
        if(!i) continue;
        for(int n=j+1;n<i;n++){
            const auto& r=ray[n];
            double h=(n==j+1?1-frac:1)*dt;
            gapN+=.5*h*(r.N+l.N);
            gapQ+=.5*h*(r.Q+l.Q);
            pi+=.5*h*(r.N*r.p+l.N*l.p);
            if(n>j+1 || !crossed){
                minD=min(minD,(r.r-l.r)/dt);
                double action=(r.p+l.p)*(r.r-l.r)-(r.l+l.l)*(r.t-l.t);
                err=max(err,abs(action/(dt*(r.C+l.C))-1));
            }
            l=r;
        }
    }
    const double Ps=(out+normal)/cube(S);
    double H=sqrt(sq(sig)-1-1/sq(T)+ms/sq(sq(T))),XR=T*(sig+H),C=a*XR;
    auto launch=[&](int k){
        double w=share[k];
        return Ray{T,(1+mu[k])/XR,0,T*sqrt(1-sq(mu[k])),w*out/C,w*qr,C};
    };
    auto boundary=[&](int k){
        auto v=launch(k);
        return Point{T,v.N*v.p*(1+mu[k])/(C*XR*mu[k]),v.q()};
    };
    // Extrapolate launch data in the last cell only, then replace with the
    // constraint solution before saving a ray or evaluating the boundary ODE.
    if(i){
        auto& x=predictor?beams[0].pred:beams[0].x;
        C=x[i-1].C+(i>=2?x[i-1].C-x[i-2].C:0.);
        XR=T*(sig+sqrt(sq(sig)-1-1/sq(T)+(z[mOuter]+(1-force)*z[badMass])/sq(sq(T))));
    }
    double guess=C;
    for(int k=0;k<count;k++)beams[k].nodes[i]=boundary(k);
    auto spread=[&](const Point* row){
        double w=0;
        for(int k=0;k<count;k++)for(int j=0;j<k;j++)
            w+=row[k].B*row[j].B*sq(row[k].q-row[j].q);
        return w;
    };
    auto advance=[&](const Ray& v,int k,const Point* row){
        double forceSum=0;
        for(int j=0;j<count;j++)if(j!=k) forceSum+=row[j].B*(v.q()-row[j].q);
        return slope(v,a,m,forceSum);
    };
    double r=S,B=0,QB=0;
    for(int k=0;k<count;k++){
        B+=left[k].B;
        QB+=left[k].B*left[k].q;
    }
    double weight=a*B/sq(r),source=a*((1+sq(r))*B+QB);
    double variance=sq(a/r)*spread(left);
    double transport=a*((r+m/cube(r))*B-QB/r),drift=0,volume=0;
    for(int k=0;k<count;k++){
        auto& f=beams[k];
        auto& ray=predictor?f.pred:f.x;
        auto& rate=predictor?f.g:f.a;
        for(int n=f.first;n<index[k];n++)
            rate[n]=advance(ray[n],k,left);
    }
    // Walk the sorted union. Interpolate only within a single family's labels.
    while(r<T){
        Point next[3],mid[3];
        double x=T;
        for(int k=0;k<count;k++){
            next[k]=beams[k].nodes[index[k]];
            x=min(x,next[k].r);
        }
        double d=x-r;
        assert(d>0);
        B=QB=0;
        for(int k=0;k<count;k++){
            const auto &l=left[k],&g=next[k];
            double t=(x-l.r)/(g.r-l.r);
            mid[k]={x,l.B+t*(g.B-l.B),l.q+t*(g.q-l.q)};
            B+=mid[k].B;
            QB+=mid[k].B*mid[k].q;
        }
        a=(a+d*weight)/(1-d*B/sq(x));
        weight=a*B/sq(x);
        double right=a*((1+sq(x))*B+QB);
        am+=d*(source+right);
        source=right;
        m=am/a;
        assert(a>0 && metric(x,m)>0);
        double w=sq(a/x)*spread(mid);
        double t=a*((x+m/cube(x))*B-QB/x);
        drift+=d*(variance+w);
        volume+=.5*d*(transport+t);
        variance=w;
        transport=t;
        for(int k=0;k<count;k++)if(next[k].r==x && x<T){
            int n=index[k]++;
            auto& f=beams[k];
            auto& ray=predictor?f.pred:f.x;
            auto& rate=predictor?f.g:f.a;
            rate[n]=advance(ray[n],k,mid);
            left[k]=next[k];
        }
        r=x;
    }
    H=sqrt(sq(sig)-1-1/sq(T)+m/sq(sq(T)));
    XR=T*(sig+H);
    C=a*XR;
    assert(C>0 && H>0);
    Point edge[3];
    for(int k=0;k<count;k++)edge[k]=boundary(k);
    for(int k=0;k<count;k++){
        auto& f=beams[k];
        auto& ray=predictor?f.pred:f.x;
        auto& rate=predictor?f.g:f.a;
        assert(index[k]==i);
        auto v=ray[i]=launch(k);
        rate[i]=advance(v,k,edge);
        if(!i) minD=min(minD,C*XR*mu[k]/(1+mu[k]));
        else{
            const auto &l=ray[i-1];
            gapN+=.5*dt*(v.N+l.N);
            gapQ+=.5*dt*(v.Q+l.Q);
            pi+=.5*dt*(v.N*v.p+l.N*l.p);
            minD=min(minD,(T-l.r)/dt);
            double action=(v.p+l.p)*(T-l.r)+(v.l+l.l)*l.t;
            err=max(err,abs(action/(dt*(v.C+l.C))-1));
        }
    }
    double I=out/(cube(T)*C*C),j=(1-reflect)*I,P=(1+average)*I,dR=C*T*H;
    o.k=H;o.m=m;o.C=C;o.ms=ms;o.j=j;o.P=P;o.Ps=Ps;o.out=out;
    o.chargeGap=gapQ;o.inGap=gapN;o.action=err;o.spacing=minD;
    o.pi=pi;o.rate=drift/a;o.lag=abs(C-guess)/C;
    State f{};
    f[s]=Y;f[y]=A*((3*b*pe/S-Ps)/E-2*E)-S;
    f[Sigma]=-in.L/cube(S)-3*Y*(E+pe)/S;
    f[R]=dR;f[tau]=C;f[rho]=C*(2*j-3*(1+wall)*H*z[rho]);
    f[mInner]=-4*(b*in.L+Y*cube(S)*Ps);
    f[mOuter]=-4*C*sq(sq(T))*(sig*j+H*P);
    f[kCheck]=C*(1/sq(T)-2*m/sq(sq(T))-3*(1+wall)*sig*z[rho]-2*P);
    f[energy]=2*C*cube(T)*j;
    f[wallWork]=3*wall*sq(T)*z[rho]*dR;
    f[sourceWork]=3*sq(S)*Y*pe;
    f[fresh]=in.L;f[incident]=out/C;f[returned]=reflect*out/C;
    f[hit]=out-in.L;f[storedQ]=(1-reflect)*qr;f[freshQ]=in.q;
    f[emittedN]=reflect*out/C;f[receivedN]=hitN;
    f[impulse]=cube(S)*Ps;f[loadR]=C*cube(T)*P;f[hitNormal]=normal;
    f[hit0]=o.back[0];f[hit1]=o.back[1];
    f[badMass]=o.rate;
    f[piCheck]=C*cube(T)*(P-j)/XR-(cube(S)*Ps-in.L)/X+volume;
    return f;
}
int main(int argc,char** argv) {
    assert(argc==7 || argc==10 || argc==12);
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
    int n=countSteps=stoi(argv[2]);
    reflect=stod(argv[3]);
    double share=stod(argv[4]);
    force=argc>=10?stod(argv[7]):1.;
    wall=argc>=10?stod(argv[8]):1./3;
    shift=argc>=10?stod(argv[9]):0.;
    assert(0<=share-shift && share-shift<=1 && 0<=share && share<=1 && 0<=wall && wall<=1);
    assert(reflect>=0 && reflect<=1 && table.size()==4129 && n>=516 && n<=33024);
    dt=.516/n;
    // Append the third conditional share and speed for a three-cone run.
    double third=argc==12?stod(argv[10]):0;
    assert(third>=0 && third<=1-share && third<=1-share+shift);
    Beams beams;
    beams.emplace_back(n,reflect*share,stod(argv[5]));
    beams.emplace_back(n,reflect*(1-share-third),stod(argv[6]));
    if(argc==12) beams.emplace_back(n,reflect*third,stod(argv[11]));
    State z{};
    z[s]=1.8;z[R]=2.;
    z[Sigma]=(sqrt(1+sq(z[s]))-sqrt(metric(z[s],8)))/(2*z[s]);
    z[mInner]=z[mOuter]=8;z[kCheck]=sqrt(sq(1.125)-1-.25+.5);
    cout<<setprecision(16)<<"u,s,y,Sigma,R,tau,rho,mInner,mOuter,kCheck,energy,wallWork,sourceWork,"
         "fresh,incident,returned,hit,storedQ,freshQ,emittedN,receivedN,impulse,loadR,hitNormal,"
         "hit0,hit1,badMass,piCheck,k,m,C,ms,j,P,Ps,out,chargeGap,inGap,action,spacing,pi,rate,lag,"
         "v0,v1,dv0,dv1,back0,back1";
    if(argc==12)cout<<",v2,dv2,back2";
    cout<<'\n';
    for(int i=0;i<=n;i++){
        Obs o{};
        auto f=eval(z,beams,false,i,o);
        cout<<dt*i;
        for(double x:z)cout<<','<<x;
        for(double x:{o.k,o.m,o.C,o.ms,o.j,o.P,o.Ps,o.out,o.chargeGap,o.inGap,o.action,
                      o.spacing,o.pi,o.rate,o.lag,o.v[0],o.v[1],o.dv[0],o.dv[1],o.back[0],o.back[1]})
            cout<<','<<x;
        if(argc==12)cout<<','<<o.v[2]<<','<<o.dv[2]<<','<<o.back[2];
        cout<<'\n';
        if(i==n)break;
        State yp;
        for(int j=0;j<nvar;j++)yp[j]=z[j]+dt*f[j];
        for(auto& b:beams){
            while(b.first<i && b.x[b.first+1].r<=z[s]) ++b.first;
            for(int j=b.first;j<=i;j++){
                auto r=b.x[j];
                r.r+=dt*b.a[j].r;r.p+=dt*b.a[j].p;r.t+=dt*b.a[j].t;
                b.pred[j]=r;
            }
        }
        auto g=eval(yp,beams,true,i+1,o);
        for(int j=0;j<nvar;j++)z[j]+=.5*dt*(f[j]+g[j]);
        for(auto& b:beams)for(int j=b.first;j<=i;j++){
            b.x[j].r+=.5*dt*(b.a[j].r+b.g[j].r);
            b.x[j].p+=.5*dt*(b.a[j].p+b.g[j].p);
            b.x[j].t+=.5*dt*(b.a[j].t+b.g[j].t);
        }
    }
}
