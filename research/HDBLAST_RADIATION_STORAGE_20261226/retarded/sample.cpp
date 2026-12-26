    int histories=0,rate=0;
    vector<double> impact;
    void setup(double residence,int count,int tableRate){
        histories=count;rate=tableRate;
        need(rate>=1000 && rate<=50000 && residence>=0 && residence<=.02);
        auto ages=history(count);
        vector<Beam> unit=beams;
        beams.clear();
        for(auto b:unit){
            for(auto t:ages) beams.push_back({b.q,b.w*t.second});
        }
        K=int(beams.size());
        need(K<=cap);
        for(auto& block:base.field)
            for(int i=1;i<K;++i) block.ray[i].m=block.ray[0].m;
        impact.resize((rate+4)*K);
        for(int j=-1;j<=rate+2;++j){
            double s=double(j)/rate;
            double b=A-2*e*density(s);
            for(int h=0;h<count;++h){
                double r=inject(s,residence,ages[h].first);
                double deficit=delta*response(r);
                double t=deficit*(2-deficit);
                double sigma=density(r),J=sigma*(g-8*sigma);
                double width=1.01*J/(800*std::pow(sigma/.10278215,2.5));
                for(int k=h;k<K;k+=count){
                    double q=t*sqrt(t)+qshift+beams[k].q*width;
                    impact[(j+1)*K+k]=sq(e*std::cbrt(q)/b);
                }
            }
        }
    }

    Stream sample(const Medium& p,int i,double F) const {
        Source v(p.m);
        double age=max(0.,8-p.m);
        need(age<1);
        double at=age*rate;
        int index=int(at);
        double f=at-index;
        const double* b=&impact[index*K+i];
        double l=(1-f)*(2-f)*((1+f)*b[K]/2-f*b[0]/6)
               + f*(1+f)*((2-f)*b[2*K]/2-(1-f)*b[3*K]/6);
        double scale=exp(p.eta);
        double L=l/sq(scale);
        double c=sqrt(1-L*F);
        need(c>.9 && c<=1);
        return {scale,sq(1-c)/c,L/(c*(1+c)),c,v.jac};
    }
