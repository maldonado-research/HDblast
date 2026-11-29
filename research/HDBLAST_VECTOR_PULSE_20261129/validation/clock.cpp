// First-event benchmark for the actual pair scheduler and collision update.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

struct V { double x=0., y=0., z=0.; };
V operator+(V a, V b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
V operator-(V a, V b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
V operator*(double c, V v) { return {c*v.x, c*v.y, c*v.z}; }
double dot(V a, V b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
double length(V a) { return std::sqrt(dot(a,a)); }
V cross(V a, V b) { return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
double energy(double m, V p) { return std::sqrt(m*m+dot(p,p)); }
struct Particle { V u; double sign, birth; };
#include "collide.hpp"

int main(int argc, char** argv) {
    if (argc != 10) throw std::runtime_error("Use mode s density radius birth trials tape output seed");
    std::string mode(argv[1]);
    double s=std::stod(argv[2]), density=std::stod(argv[3]), a=std::stod(argv[4]);
    double birth=std::stod(argv[5]);
    int trials=std::stoi(argv[6]);
    const V beam={0.,0.,a*std::sqrt(s/4.-1.)};
    const bool omit_band = mode.find("cut") != std::string::npos;
    VectorCollisions collision(4,density,std::stoull(argv[9]),mode=="pole",argv[7],omit_band);
    for (int t=0;t<trials;++t) {
        const double born=t+birth;
        const double pos_birth=mode=="negative" ? t+2. : born;
        const double neg_birth=mode=="positive" ? t+2. : born;
        std::vector<Particle> box={{beam,1.,pos_birth},{beam,-1.,neg_birth},
                                   {(-1.)*beam,1.,pos_birth},{(-1.)*beam,-1.,neg_birth}};
        if (mode.rfind("separated",0)==0 || mode=="pole") {
            box[1].u=(-1.)*beam;
            box[2].u=beam;
        } else if (mode=="comoving") {
            for (auto& p:box) p.u=beam;
        }
        collision.step(box,4,.25,t,t+1.,a);
    }
    collision.save(argv[8]);
}
