// Source additions to the shared-field solver. Only the angular assignment changes.
struct Past {double q0, width;};
struct Branch { double scale, node, weight; };
vector<Branch> bins;
double lifetime;
void setup(int order){
    if(order==0){check(lifetime==0); bins.push_back({0,0,1});return;}
    // Gauss-Laguerre rules for the negative log of the conditional quantile.
    for(double scale:{1.,2.}){
        if(order==1) bins.push_back({scale,1,.5});
        if(order==2){
            for(double x:{-1.,1.})
                bins.push_back({scale,2+x*sqrt(2.),.25*(1-x/sqrt(2.))});
        }
        if(order==3){
            bins.push_back({scale,.4157745567834791,.5*.711093009929173});
            bins.push_back({scale,2.294280360279042,.5*.2785177335692408});
            bins.push_back({scale,6.289945082937479,.5*.01038925650158614});
        }
    }
    check(lifetime>0&&lifetime<=.00032&&int(bins.size())==2*order);
}
double current(double s){
    double S=sigma(s);
    return S*(g-8*S)*power(s);
}
double past(double s,Branch b){
    if(s==0 || lifetime==0) return s;
    double t=lifetime*b.scale, lo=0,hi=s;
    double target=current(s)*exp(-b.node);
    for(int iter=0;iter<54;++iter){
        double m=(lo+hi)*.5;
        if(current(m)*exp((m-s)/t)<target) lo=m;
        else hi=m;
    }
    double r=.5*(lo+hi);
    check(abs(current(r)*exp((r-s)/t)/target-1)<3e-11);
    return r;
}
