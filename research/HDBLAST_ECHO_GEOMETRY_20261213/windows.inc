    // Inserted into Solver by partial.py. Window endpoints are in hundredths of s.
    struct Window {
        int start, end;
        I target, coef, mass, radius, B, Q;
        bool seen=false;
        Window(int a,int b):start(a),end(b),target(I(a,b)/100){}
        void include(I t,I L,I H,I V,I u,I r){
            if(t.r<target.l || t.l>target.r)return;
            check(H.r<0,"window past contraction");
            I a=1/root(L);
            I e=V+sq(u)/2+r+sym(8.01e-14);
            I A=a*(3*sq(u)+4*r+sym(1.011e-10));
            I M=(sq(H)+L-e*(2+e))/sq(L);
            I c=1+e-H;
            I y=I(0,1)/100;
            I q=1-M*(6*L+4*c*y/a+sq(c*y));
            check(M.l>0 && c.l>0 && A.l>0 && A.r<.29999 && q.l>=-10,"optical domain");
            auto grow=[&](I &x,I v){x=seen?hull(x,v):v;};
            grow(coef,A);grow(mass,M);grow(radius,a);grow(B,c);grow(Q,q);
            seen=true;
        }
        void report(I s) const {
            check(seen && s.l>target.r,"insufficient window");
            printf("window%d_%d",start,end);
            for(I v:{coef,mass,radius,B,Q})printf(" %.17g %.17g",v.l,v.r);
            puts("");
        }
    };
    vector<Window> windows;
    void prepare(){
        check(clock.r<1,"input overlaps an optical window");
        for(int i=100;i<420;i+=10)windows.emplace_back(i,i+10);
        for(int j=100;j<=370;j+=10)windows.emplace_back(j,j+50);
        windows.emplace_back(324,326);
    }
