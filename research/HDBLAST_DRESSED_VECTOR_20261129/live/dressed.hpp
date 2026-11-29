// Finite-mass opposite-charge elastic J=1 prescriptions on the HDblast shell.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hd29_dressed {
using Complex = std::complex<double>;
using Coeff = std::array<Complex,5>;
constexpr double vector_mass = 8300.;
constexpr double m = 1./vector_mass;
constexpr double w = .035;
constexpr double sqrt_half = .7071067811865475244008443621;

inline double frobenius2(const Coeff& c) {
    return 2.*(std::norm(c[0])+4.*std::norm(c[1])+std::norm(c[2])+std::norm(c[3])+std::norm(c[4]));
}

struct Point {
    double x, s, r, coefficient_norm2;
    Coeff f;

    // m_f=1/8300 in the internal M=1 units. The returned spin average excludes g^4.
    double kernel(double z) const {
        if (!(z>=-1. && z<=1.)) throw std::domain_error("Invalid dressed scattering cosine");
        const double transverse=std::sqrt((1.-z)*(1.+z));
        const double inv=1./(1.+.5*r*(1.-z));
        const double ae=(2.*s-6.*m*m+2.*m*m*z)*inv;
        const double ao=(s-2.*m*m)*(1.+z)*inv;
        const double flip=m*x*transverse*inv;
        const double dbl=2.*m*m*(1.-z)*inv;
        // Multiplicities of the five spin sums are 2,8,2,2,2.
        return .5*(std::norm(ae+z*f[0])+4.*std::norm(flip-sqrt_half*transverse*f[1])
                  +std::norm(dbl+z*f[2])+std::norm(ao+.5*(1.+z)*f[3])
                  +std::norm(-dbl+.5*(1.-z)*f[4]));
    }

    double delta_bound() const { return .25*s*coefficient_norm2; }
};

class Table {
    struct Node {
        double x, logx;
        std::array<Coeff,2> coeff;
        std::array<double,2> norms;
    };
    std::vector<Node> rows;
    std::array<double,2> maxima{};

    size_t lower_index(double x, int scheme) const {
        if (scheme<0 || scheme>1) throw std::domain_error("Unknown repair prescription");
        if (!(x>=rows.front().x*(1.-5e-15) && x<=rows.back().x*(1.+5e-15)))
            throw std::domain_error("Pair energy outside dressed table");
        auto next=std::upper_bound(rows.begin(),rows.end(),x,
            [](double energy,const Node& row){return energy<row.x;});
        if (next==rows.begin()) return 0;
        if (next==rows.end()) return rows.size()-2;
        return static_cast<size_t>(next-rows.begin()-1);
    }

public:
    explicit Table(const std::string& path) {
        std::ifstream in(path);
        Node row{};
        if (!in) throw std::runtime_error("Cannot open dressed coefficient table");
        while (in>>row.x) {
            row.logx=std::log(row.x);
            if (!std::isfinite(row.logx) || (!rows.empty() && row.x<=rows.back().x))
                throw std::runtime_error("Invalid dressed energy grid");
            for (int scheme=0;scheme<2;++scheme) {
                for (auto& c:row.coeff[scheme]) {
                    double re,im;
                    if (!(in>>re>>im) || !std::isfinite(re) || !std::isfinite(im))
                        throw std::runtime_error("Invalid dressed coefficient");
                    c=Complex(re,im);
                }
                row.norms[scheme]=std::sqrt(frobenius2(row.coeff[scheme]));
                maxima[scheme]=std::max(maxima[scheme],row.norms[scheme]);
            }
            rows.push_back(row);
        }
        if (!in.eof() || rows.size()<2) throw std::runtime_error("Invalid dressed coefficient table");
    }

    double max_x() const { return rows.back().x; }
    bool contains(double pair_s) const {
        const double x=std::sqrt(pair_s)/vector_mass;
        return pair_s>=4. && x>=rows.front().x*(1.-5e-15) && x<=max_x()*(1.+5e-15);
    }

    Point at(double pair_s, int scheme) const {
        double x=std::sqrt(pair_s)/vector_mass;
        size_t i=lower_index(x,scheme);
        const double s=pair_s/(vector_mass*vector_mass);
        const double r=std::max(0.,(pair_s-4.)/(vector_mass*vector_mass));
        const Node& a=rows[i]; const Node& b=rows[i+1];
        const double t=std::clamp((std::log(x)-a.logx)/(b.logx-a.logx),0.,1.);
        Coeff c{};
        for (size_t k=0;k<c.size();++k) c[k]=a.coeff[scheme][k]+t*(b.coeff[scheme][k]-a.coeff[scheme][k]);
        const double mu=m/x;
        const double y=w*(s+2*m*m)*std::sqrt(r/s);
        // 48 pi a_pole /(g^2 beta) kept analytic, including the velocity threshold.
        const Complex pole=-4.*(s+2*m*m)/Complex(s-1.,y)/(1.+2.*mu*mu);
        const double projector[]={mu*mu,-sqrt_half*mu,-mu*mu,.5,-.5};
        Coeff f{};
        for (size_t k=0;k<c.size();++k) f[k]=x*c[k]+pole*projector[k];
        return {x,s,r,frobenius2(c),f};
    }

    double local_coefficient_bound(double pair_s,int scheme) const {
        const size_t i=lower_index(std::sqrt(pair_s)/vector_mass,scheme);
        return std::max(rows[i].norms[scheme],rows[i+1].norms[scheme]);
    }
    double global_coefficient_bound(int scheme) const { return maxima.at(scheme); }
};
} // namespace hd29_dressed
