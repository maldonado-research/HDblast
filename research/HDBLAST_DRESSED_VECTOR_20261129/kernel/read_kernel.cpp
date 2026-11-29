#include <iostream>
#include <iomanip>
#include "dressed.hpp"
int main(int argc,char** argv) {
    if (argc!=2) return 2;
    hd29_dressed::Table table(argv[1]);
    double x,z; std::cout<<std::setprecision(17);
    while (std::cin>>x>>z) {
        const double s=x*x*8300.*8300.;
        auto p=table.at(s,0), k=table.at(s,1);
        std::cout<<p.kernel(z)<<" "<<k.kernel(z)<<"\n";
    }
}
