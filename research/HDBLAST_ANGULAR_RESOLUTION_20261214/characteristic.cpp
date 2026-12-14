// C++17. See waves.md for coordinates and the area quadratures.
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace {
struct Pair { double r, p; };
inline Pair inc(Pair v, double w, Pair k) {
    return {v.r + w*k.r, v.p + w*k.p};
}
struct Potential {double slope, constant;};
inline Potential value(Pair v, const double *s, double h, bool flat) {
    // Store h^2 F/4 as an affine function of the angular eigenvalue.
    const double w = h*h/16;
    if (flat) return {w,0};
    const double r2=v.r*v.r, sc=w*v.p/s[1];
    return {sc/r2,sc*(3/(4*r2)+3.75+2.25*s[2]/(r2*r2))};
}
inline Pair rhs(Pair v, const double *s) {
    const double r=v.r, B=s[1], M=s[2];
    return {0.5*(1+r*r-M/(r*r))/B,(r+M/(r*r*r))*v.p/B};
}
}

// shell samples on half steps contain (a, B, M).
// drive arrays and output have one column for every mode and time profile.
extern "C" int trace(int N, int m, double h, int flat, const double *shell,
                     const double *robin, const double *lambda, const double *drive,
                     double *out) {
    std::vector<double> field((N+1)*m), flux(m);
    std::vector<Potential> last(N+1), now(N+1);
    last[0]=value({shell[0],shell[0]*shell[0]*shell[1]},shell,h,flat);
    std::fill(out,out+m,0.);
    for (int j=1; j<=N; ++j) {
        // Advance the new outgoing label backwards from the shell.
        const double *s=shell+6*j;
        Pair v{s[0],s[0]*s[0]*s[1]};
        now[j]=value(v,s,h,flat);
        for (int i=j-1; i>=0; --i) {
            s=shell+6*i;
            if (!flat) {
                Pair a=rhs(v,s+6), b=rhs(inc(v,-h/2,a),s+3);
                Pair c=rhs(inc(v,-h/2,b),s+3), d=rhs(inc(v,-h,c),s);
                v.r-=h*(a.r+2*b.r+2*c.r+d.r)/6;
                v.p-=h*(a.p+2*b.p+2*c.p+d.p)/6;
                if (!(v.r>3.6 && v.r<4.7 && v.p>0)) return 1;
            }
            now[i]=value(v,s,h,flat);
        }
        std::fill(flux.begin(),flux.end(),0.);
        for (int i=1; i<j; ++i) {
            double *u=field.data()+m*i;
            // flux holds the complete contribution of rows strictly below i.
            for (int k=0; k<m; ++k) {
                double f=last[i].slope*lambda[k]+last[i].constant;
                double g=now[i].slope*lambda[k]+now[i].constant;
                const double before=u[k];
                const double delta=(flux[k]-(f+g)*before)/(1+g);
                flux[k]=2*delta-flux[k];
                u[k]=before+delta;
            }
        }
        // Integrate the remaining triangle and the Robin data along its diagonal.
        for (int k=0; k<m; ++k) {
            const int q=j*m+k;
            const double a=out[q-m], b=field[q-m];
            const double wa=(last[j-1].slope*lambda[k]+last[j-1].constant)*4/3;
            const double wb=(now[j-1].slope*lambda[k]+now[j-1].constant)*4/3;
            const double wd=(now[j].slope*lambda[k]+now[j].constant)*4/3;
            const double den=1-h*robin[j]/2+wd;
            if (!(den>0)) return 2;
            const double source=h*(drive[q-m]+drive[q]+robin[j-1]*a)/2;
            const double f=(2*b-a+source-wa*a-wb*b)/den;
            out[q]=field[q]=f;
        }
        last.swap(now);
    }
    return 0;
}
