// Three physical k=2 Maxwell coefficients in a Gaussian-normal collar.
// The wall trace supplies a,H,e,p,E. The radial constraints determine the metric
// at each RK stage. Initial nodal waves and tube time come from the parent.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

using std::array;
using std::vector;
using Node = array<double,9>;    // Cartesian mode, then inward/outward/potential
using Metric = array<double,5>;  // r, r_x, u, N, N_x
constexpr array<double,4> lob{-1.,-.4472135954999579393,.4472135954999579393,1.};
constexpr array<double,4> weight{1./6.,5./6.,5./6.,1./6.};

vector<double> read_file(const std::string &path) {
    std::ifstream f(path,std::ios::ate|std::ios::binary);
    if (!f) throw std::runtime_error("Missing input "+path);
    std::streamoff bytes=f.tellg();
    if(bytes<0||bytes%sizeof(double)) throw std::runtime_error("Truncated "+path);
    vector<double> values(bytes/sizeof(double));
    f.seekg(0);
    if(bytes && !f.read(reinterpret_cast<char*>(values.data()),bytes))
        throw std::runtime_error("Failed to read "+path);
    return values;
}

template<size_t N> array<double,N> shifted(const array<double,N>& x,const array<double,N>& v,double h){
    array<double,N> z;
    for(size_t j=0;j<N;++j)z[j]=x[j]+h*v[j];
    return z;
}

struct Solver {
    int cells,nodes,metric,interval=0,geometry_interval=0;
    bool save_geometry;
    double dx, dt_max, clock, scale;
    const double extra_start,extra_scale;
    array<double,3> emitted{};
    vector<double> wall, frozen;
    vector<Metric> g;
    vector<Node> y,v1,v2,v3,v4,stage;
    array<array<double,4>,4> D{};
    array<array<double,4>,3> mid{};

    Solver(const std::string& dir,int n,double depth,double cfl,double tau,double amplitude,int kind,bool save,double new_start,double new_scale):
        cells(n),nodes(4*n),metric(kind),save_geometry(save),
        dx(depth/n),dt_max(cfl*dx/4.),clock(tau),scale(amplitude),extra_start(new_start),extra_scale(new_scale),
        wall(read_file(dir+"/wall")),g(nodes),y(nodes),v1(nodes),v2(nodes),v3(nodes),v4(nodes),stage(nodes){
        auto init=read_file(dir+"/state");
        if(wall.size()<16 || wall.size()%8 || init.size()!=size_t(nodes*9) || cfl<=0 || cfl>.68)
            throw std::runtime_error("Invalid source or initial data");
        if(metric==0) frozen=read_file(dir+"/frozen");
        for(int k=0;k<nodes;++k)std::copy_n(init.data()+9*k,9,y[k].begin());
        for(int k=0;k<4;++k)for(int j=0;j<4;++j){
            if(k==j)for(int l=0;l<4;++l){if(l!=k)D[k][j]+=1./(lob[k]-lob[l]);}
            if(k!=j){
                D[k][j]=1./(lob[j]-lob[k]);
                for(int l=0;l<4;++l)if(l!=j && l!=k)D[k][j]*=(lob[k]-lob[l])/(lob[j]-lob[l]);
            }
            if(k<3){
                mid[k][j]=1.;
                for(int l=0;l<4;++l)if(l!=j)mid[k][j]*=(.5*(lob[k]+lob[k+1])-lob[l])/(lob[j]-lob[l]);
            }
        }
    }
    // Boundary source after the early pulse has ended. The only possibly active
    // incident channel is the second transverse component, set in tube proper time.
    double late(double tau) const {
        if(extra_scale!=0. && tau>=extra_start && tau<extra_start+.006) {
            const double phase=(tau-extra_start)/.006;
            const double s=std::sin(std::acos(-1.)*phase);
            return extra_scale*std::sqrt(8./(.018))*s*s;
        }
        const double u=(tau-6.2546)/.006+.5;
        if(u<=0 || u>=1) return 0.;
        const double s=std::sin(std::acos(-1.)*u);
        return scale*std::sqrt(8./(.018))*s*s;
    }
    // Aggregate the modal stress before applying the five radial constraints.
    // This is the scalar homogeneous projection. Cross terms in stress with
    // free angular indices are not part of these five equations.
    array<double,4> invariants(const Node& state) const {
        array<double,4> s{};
        for(int m=(metric==1 ? 2:0);m<3;++m){
            const double e=state[3*m]+state[3*m+1],z=state[3*m]-state[3*m+1],v=state[3*m+2];
            s[0]+=e*e+z*z;s[1]+=e*z;s[2]+=e*e-z*z;s[3]+=4*v*v;
        }
        return s;
    }
    static Metric radial(const Metric& g,const array<double,4>& s){
        const double r=g[0],rx=g[1],u=g[2],n=g[3],invr=1./r,r2=r*r;
        const double mr_over_r2=(1+r2+u*u-rx*rx)*invr;
        const double B2=s[3]/(r2*r2);
        return {rx,r+mr_over_r2-r*(s[0]+B2),-2*r*s[1],g[4],
                n*(1-3*mr_over_r2*invr+5*B2+s[2])};
    }
    void geometry(double t,const array<double,7>& w,const vector<Node>& fields){
        if(metric==0){
            const int width=1+5*nodes;
            const int count=int(frozen.size())/width;
            if(count<2 || t<frozen[0]-1e-12 || t>frozen[(count-1)*width]+1e-12)
                throw std::runtime_error("Frozen slice does not cover wall clock");
            while(geometry_interval+2<count && frozen[(geometry_interval+1)*width]<t)++geometry_interval;
            const auto* p=&frozen[geometry_interval*width];
            const double f=(t-p[0])/(p[width]-p[0]);
            for(int j=0;j<nodes;++j)for(int i=0;i<5;++i)
                g[j][i]=p[1+5*j+i]+f*(p[width+1+5*j+i]-p[1+5*j+i]);
            return;
        }
        Metric z{w[0],-w[0]*(1+w[2]),w[0]*w[1],1.,-1.+2*w[2]+3*w[3]};
        for(int c=0;c<cells;++c){
            const int b=4*c;
            g[b]=z;
            auto left=invariants(fields[b]);
            for(int k=0;k<3;++k){
                Node centered{};
                for(int j=0;j<4;++j)for(int m=0;m<9;++m)centered[m]+=mid[k][j]*fields[b+j][m];
                auto middle=invariants(centered),right=invariants(fields[b+k+1]);
                const double h=.5*dx*(lob[k+1]-lob[k]);
                const auto k1=radial(z,left),k2=radial(shifted(z,k1,h/2),middle);
                const auto k3=radial(shifted(z,k2,h/2),middle),k4=radial(shifted(z,k3,h),right);
                for(int j=0;j<5;++j)z[j]+=h/6*(k1[j]+2*(k2[j]+k3[j])+k4[j]);
                left=right;g[b+k+1]=z;
            }
        }
    }
    array<double,2> rhs(double t,double tau,const vector<Node>& fields,vector<Node>& deriv){
        const double* row=wall.data()+8*interval;
        const double alpha=(t-row[0])/(row[8]-row[0]);
        array<double,7> w;
        for(int j=0;j<7;++j)w[j]=row[1+j]+alpha*(row[9+j]-row[1+j]);
        geometry(t,w,fields);
        const double feed=late(tau);
        for(int j=0;j<nodes;++j){
            const int b=j/4*4,k=j%4;
            const auto& z=g[j];
            const double r=z[0],n=z[3],grad=n*z[1]/r,expand=n*z[2]/r,vel=2.*n/dx;
            for(int m=0;m<3;++m){
                const int q=3*m;
                const double i=fields[j][q],o=fields[j][q+1],v=fields[j][q+2];
                double di=0.,doo=0.;
                for(int l=0;l<4;++l){di+=D[k][l]*fields[b+l][q];doo+=D[k][l]*fields[b+l][q+1];}
                if(k==3)di+=( (j+1<nodes?fields[j+1][q]:(m==1?feed:0.))-i)/weight[k];
                if(k==0)doo-=( (j==0?w[4+m]-i:fields[j-1][q+1])-o)/weight[k];
                const double e=i+o, bz=i-o;
                const double se=(z[4]+2.*grad)*bz-2.*expand*e-4*n*v/(r*r*r);
                const double sz=(z[4]+grad)*e-expand*bz;
                deriv[j][q]=vel*di+.5*(se+sz);
                deriv[j][q+1]=-vel*doo+.5*(se-sz);
                deriv[j][q+2]=n*r*e;
            }
        }
        const auto& outer=g.back();
        return {outer[3],2*outer[3]*std::pow(outer[0],3)*feed*feed};
    }
    void make_stage(const vector<Node>& slope,double h){
        for(int j=0;j<nodes;++j)stage[j]=shifted(y[j],slope[j],h);
    }
    void advance(double t,double h){
        auto c1=rhs(t,clock,y,v1);make_stage(v1,.5*h);
        auto c2=rhs(t+.5*h,clock+.5*h*c1[0],stage,v2);make_stage(v2,.5*h);
        auto c3=rhs(t+.5*h,clock+.5*h*c2[0],stage,v3);make_stage(v3,h);
        auto c4=rhs(t+h,clock+h*c3[0],stage,v4);
        for(int j=0;j<nodes;++j)for(int m=0;m<9;++m)y[j][m]+=h/6*(v1[j][m]+2*(v2[j][m]+v3[j][m])+v4[j][m]);
        clock+=h/6*(c1[0]+2*(c2[0]+c3[0])+c4[0]);
        emitted[1]+=h/6*(c1[1]+2*(c2[1]+c3[1])+c4[1]);
    }
    void run(const std::string& dir){
        std::ofstream output(dir+"/result",std::ios::binary),snap,boundary(dir+"/boundary",std::ios::binary);
        if(save_geometry)snap.open(dir+"/geo",std::ios::binary);
        const int count=wall.size()/8;
        for(int row=0;row<count;++row){
            if(row){
                interval=row-1;
                const double t=wall[8*interval],dt=wall[8*row]-t;
                const int n=int(std::ceil(dt/dt_max));
                if(n<=0)throw std::runtime_error("Wall times out of order");
                for(int j=0;j<n;++j)advance(t+(dt*j)/n,dt/n);
            }
            const double t=wall[8*row];
            array<double,7> w;std::copy_n(wall.data()+8*row+1,7,w.begin());
            geometry(t,w,y);
            double nmin=g[0][3],nmax=nmin;
            for(const auto& z:g){nmin=std::min(nmin,z[3]);nmax=std::max(nmax,z[3]);}
            if(!(nmin>0 && g.back()[0]>0 && std::isfinite(clock))) throw std::runtime_error("Invalid evolved collar");
            const double vals[]={y[0][0],y[0][3],y[0][6],clock,g.back()[3],g.back()[0],0,late(clock),0,
                y.back()[1],y.back()[4],y.back()[7],emitted[0],emitted[1],emitted[2],nmin,nmax};
            output.write(reinterpret_cast<const char*>(vals),sizeof(vals));
            const double ends[]={g.back()[1],g.back()[2],y.front()[2],y.front()[5],y.front()[8],
                                 y.back()[2],y.back()[5],y.back()[8]};
            boundary.write(reinterpret_cast<const char*>(ends),sizeof(ends));
            if(save_geometry)for(const auto& z:g)snap.write(reinterpret_cast<const char*>(z.data()),5*sizeof(double));
        }
        if(!output || !boundary || (save_geometry && !snap))throw std::runtime_error("Could not write result");
    }
};

int main(int argc,char** argv){
    if(argc!=9 && argc!=11)throw std::runtime_error("Expected directory,cells,depth,cfl,tube clock,feed scale,metric id,save, optional pulse start and scale");
    Solver solver(argv[1],std::stoi(argv[2]),std::stod(argv[3]),std::stod(argv[4]),std::stod(argv[5]),
                  std::stod(argv[6]),std::stoi(argv[7]),std::stoi(argv[8])!=0,
                  argc==11?std::stod(argv[9]):0.,argc==11?std::stod(argv[10]):0.);
    solver.run(argv[1]);
}
