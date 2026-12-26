// For the two equal branches, positive Gaussian quadratures for the mixture
// .5 exp(-d) + .25 exp(-d/2). Check every moment through degree 2m-1.
using Node=std::pair<double,double>;
vector<Node> history(int m){
    vector<Node> q;
    if(m==3) q={
        {0.6652443588863496,0.7698717454727356},
        {4.059756519173026,0.22347209844121252},
        {12.109820550512053,0.006656156086051832}};
    if(m==5) q={
        {0.4368708061669546,0.5974207671550618},
        {2.477514367355308,0.3499928716708515},
        {6.77616914372263,0.05039720515039118},
        {13.812621293916395,0.002175327210669378},
        {24.946636684669016,1.3828813026125299e-05}};
    if(m==7) q={
        {0.3272823293466985,0.48617035858708807},
        {1.80581856027415,0.3969276903896412},
        {4.7753402629510004,0.10378389404310756},
        {9.470430028563658,0.012483630535543385},
        {16.066515657070394,0.0006252547858940157},
        {25.183678864894247,9.153434699831834e-06},
        {38.51308836359766,1.8224025918760938e-08}};
    need(int(q.size())==m);
    double fac=1;
    for(int p=0;p<2*m;++p){
        double t=0;
        for(auto [d,w]:q){ need(d>0 && w>0); t+=w*std::pow(d,p); }
        need(abs(t/(.5*(1+(1<<p))*fac)-1)<3e-14);
        fac*=p+1;
    }
    return q;
}

double density(double s){
    double x=s<=0?0:s>=.1?s-.05:(s-.1/pi*std::sin(10*pi*s))/2;
    return g/(8+C*exp(g*x));
}

double power(double s){
    double v=density(s);
    return v*(g-8*v)*(s>=.1?1:sq(std::sin(5*pi*s)));
}

double survival(double d){
    double h=exp(-.5*d);
    return h*(1+h)/2;
}

// Solve J(r) survival((s-r)/residence) = J(s) survival(node).
// This single inverse CDF covers both residence times, including startup.
double inject(double s,double residence,double node){
    if(s<=0 || residence==0) return max(0.,s);
    double ref=power(s)*survival(node), low=0, high=s;
    for(int j=0;j<55;++j){
        double r=(low+high)/2;
        if(power(r)*survival((s-r)/residence)<ref) low=r;
        else high=r;
    }
    double r=(low+high)/2;
    need(r>0 && r<=s && abs(power(r)*survival((s-r)/residence)/ref-1)<1e-8);
    return r;
}
