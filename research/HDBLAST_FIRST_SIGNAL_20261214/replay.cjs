'use strict';
// Interval operations on decimals backed by integers. Each bound is a multiple of 10^-24.
function check(test, why) { if (!test) throw Error(why); }
const unit = 10n**24n;
const floor = (x,y) => x>=0n ? x/y : -((-x+y-1n)/y);
const ceil = (x,y) => -floor(-x,y);
function integerRoot(n) {
    check(n>=0n, 'negative radicand');
    if(n<2n) return n;
    let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));
    for(;;) {
        const b=(a+n/a)/2n;
        if(b>=a) return a;
        a=b;
    }
}
function I(a) {
    if (Array.isArray(a)) return a;
    if (typeof a==='number') check(Number.isSafeInteger(a),'decimal input must be a string');
    const s=String(a);
    check(/^-?\d+(\.\d{1,24})?$/.test(s),'decimal '+s);
    const [n,d='']=s.replace('-','').split('.');
    const x=(s[0]==='-'?-1n:1n)*(BigInt(n)*unit+BigInt(d.padEnd(24,'0')));
    return [x,x];
}
function span(a,b) {
    const x=I(a)[0], y=I(b)[1];
    check(x<=y,'empty bound');
    return [x,y];
}
const low=a=>[I(a)[0],I(a)[0]];
const high=a=>[I(a)[1],I(a)[1]];
const hull=(a,b)=>[a[0]<b[0]?a[0]:b[0],a[1]>b[1]?a[1]:b[1]];
const cut=(a,b)=>span(a[0]>b[0]?a:b,a[1]<b[1]?a:b);
function add(x,y) { const [a,b]=I(x),[c,d]=I(y); return [a+c,b+d]; }
function sub(x,y) { const [a,b]=I(x),[c,d]=I(y); return [a-d,b-c]; }
function mul(...xs) {
    return xs.map(I).reduce(([a,b],[c,d])=>{
        const z=[a*c,a*d,b*c,b*d];
        return [floor(z.reduce((p,q)=>p<q?p:q),unit),ceil(z.reduce((p,q)=>p>q?p:q),unit)];
    });
}
function div(a,b) {
    const [x,y]=I(b);
    check(x>0n,'nonpositive denominator');
    return mul(a,[floor(unit*unit,y),ceil(unit*unit,x)]);
}
function root(a) {
    const [x,y]=I(a);
    return [integerRoot(x*unit),integerRoot(y*unit)+1n];
}
const sq=x=>mul(x,x), cube=x=>mul(x,x,x);
const inside=(q,a,b)=>I(q)[0]>I(a)[1] && I(q)[1]<I(b)[0];
function decimal(x,upper=false,digits=12) {
    const v=(upper?ceil:floor)(x[+upper],10n**BigInt(24-digits));
    const s=(v<0n?-v:v).toString().padStart(digits+1,'0');
    return (v<0n?'-':'')+s.slice(0,-digits)+'.'+s.slice(-digits);
}
function parse(csv) {
    const [head,...rows]=csv.trim().split(/\r?\n/);
    const fields=head.split(',');
    return rows.map(line=>{
        const bits=line.split(',');
        check(bits.length===fields.length,'CSV shape');
        return Object.fromEntries(fields.map((k,i)=>[k,bits[i]]));
    });
}
const families={'-1.0':'fixed','-0.316':'negative','-0.3':'negative','0.0':'matched','0.299':'positive','0.31':'positive','1.0':'free'};
const order=['fixed','negative','matched','positive','free'];
const band=(r,key)=>span(r[key+'_min'],r[key+'_max']);
const tick=s=>{const i=I(s)[0]*100n;check(i%unit===0n,'clock tick');return Number(i/unit);};
function collect(csv) {
    const groups=new Map(),rows=parse(csv);
    check(rows.length===3416,'expected complete archive');
    for(const row of rows) {
        const k=[row.case,row.R_min,row.R_max,row.refinement].join('/');
        if(!groups.has(k)) groups.set(k,new Map());
        const d=groups.get(k);
        const key=tick(row.s0)+'/'+tick(row.s1);
        check(!d.has(key) && Object.hasOwn(families,row.R_min),'duplicate or unknown');
        d.set(key,row);
    }
    check(groups.size===56 && [...groups.values()].every(g=>g.size===61),'archive coverage');
    return groups;
}
// Derivation in geometry.md. The earlier result puts every binary64 a0 in (4.699999,4.7).
function flight(group,start,stop) {
    const row=group.get(start+'/'+stop);
    check(inside(row.a0,'4.699999','4.7'),'contact radius');
    const ell=div(stop-start,mul(100,span('4.699999','4.700')));
    const A=band(row,'A'), b=high(A), M=band(row,'M'), a=band(row,'a'), B=band(row,'B');
    check(inside(A,'0.008','0.034') && inside(M,'9.4','9.5') && inside(a,'4.56','4.65'),'shell range');
    check(inside(ell,0,'0.12') && inside(B,1,'1.03') && inside(band(row,'Q'),-2,0),'optical domain');
    const h2lo=sub(1,mul(2,b,ell)), h2hi=div(1,h2lo);
    const depth=div(mul(b,h2hi,sq(ell)),mul(8,sub(1,div(mul(b,ell),4))));
    check(inside(depth,0,'0.00005'),'shallow depth');
    const n=stop-start===50?5:1;
    const parts=n===5?Array.from({length:5},(_,k)=>group.get((start+10*k)+'/'+(start+10*k+10))):[row];
    const excess=span(0,mul(2,b,depth));
    function direction(end) {
        let mean=I(0);
        for(let i=0;i<n;i++) {
            const weight=div(end?2*i+1:2*(n-i)-1,n*n);
            const D=sub(cut(A,band(parts[i],'A')),span(0,mul('2.045',depth)));
            check(inside(D,0,1),'nonmonotone h');
            mean=add(mean,mul(weight,D));
        }
        const moment=mul(ell,mean,span(h2lo,h2hi));
        const delta=end?sub(moment,excess):add(moment,excess);
        check(inside(delta,0,'0.005'),'endpoint');
        return div(delta,end?sub(2,delta):add(2,delta));
    }
    // Use the integrated ray identity as an independent constraint on launch.
    let weighted=I(0);
    for(let j=0;j<n;j++) {
        weighted=add(weighted,mul(div(2*(n-j)-1,2*n*n),cut(A,band(parts[j],'A'))));
    }
    const f=mul(ell,b);
    const meanF=mul(ell,sub(weighted,span(0,div(mul('2.045',depth),3))));
    const err=div(cube(f),mul(6,sub(1,f)));
    const lambda=add(meanF,span(sub(0,err),add(err,mul('1.045',sq(depth)))));
    check(inside(lambda,0,'0.003'),'launch logarithm');
    const tanh=span(sub(lambda,div(cube(lambda),3)),lambda);
    const mu=cut(direction(false),tanh), arrival=direction(true);
    const tangent=root(sub(1,sq(mu)));
    const ae=cut(a,band(parts[0],'a')), af=cut(a,band(parts[n-1],'a'));
    const shift=mul(div(ae,af),div(tangent,root(sub(1,sq(arrival)))));
    const k=sub(mul(6,M,sq(add(div(1,a),mul(B,span(0,depth))))),1);
    check(inside(k,'1.6','1.8'),'Jacobi curvature');
    const theta=span(ell,div(ell,sub(1,mul(b,ell))));
    const t=sq(theta),s=mul(k,t);
    check(inside(t,0,'0.015'),'angular size');
    const sinc=add(sub(1,div(t,6)),span(0,div(sq(t),120)));
    const jac=add(1,div(s,mul(6,sub(1,span(0,div(s,20))))));
    const area=div(mul(cube(mul(af,theta)),jac,sq(sinc)),cube(tangent));
    const pi=span('3.14159265358979','3.14159265358980');
    // Coefficients multiply Q times proper receiver excess to power 5/2.
    const cross=div(mul(4,cube(tangent),sq(shift),root(shift)),mul(5,root(2),sq(pi),root(area)));
    // Fixed angles, with the reception clock free. See fixed.md.
    const angle=div(stop-start,470);
    const gainMax=mul('0.042',sq(b),cube(angle));
    const elapsed=span(sub(angle,gainMax),angle);
    const gainMin=mul('0.041',sq(low(A)),cube(low(elapsed)));
    const lead=mul(a,span(gainMin,gainMax));
    const trunc=mul('0.5',b,span(0,sub(ell,elapsed)));
    const lambdaFixed=sub(lambda,trunc);
    check(inside(lambdaFixed,0,'0.003') && inside(lead,0,'0.000001'),'fixed endpoints');
    const muFixed=span(sub(lambdaFixed,div(cube(lambdaFixed),3)),lambdaFixed);
    const fixed=root(sub(1,sq(muFixed)));
    check(fixed[0]<=tangent[0] && fixed[1]>=tangent[1],'truncated launch containment');
    return {mu,arrival,tangent,shift,area,cross,plus:mul(tangent,cross),fixed,lead_nano:mul(lead,1000000000)};
}
function enclose(csv) {
    const groups=collect(csv),flights=new Map(),pairs=new Map();
    function grow(map,key,values) {
        if(!map.has(key)) map.set(key,values);
        else {
            const old=map.get(key);
            for(const name of Object.keys(values)) old[name]=hull(old[name],values[name]);
        }
    }
    for(const group of groups.values()) {
        const computed=new Map();
        for(const [key,row] of group) {
            const i=tick(row.s0),j=tick(row.s1);
            const outcome=flight(group,i,j);
            computed.set(key,outcome);
            grow(flights,[i,j,families[row.R_min]].join(','),outcome);
        }
        for(let i=100;i<=370;i+=10) {
            const longer=i+'/'+(i+50), shorter=i+'/'+(i+10);
            const label=families[group.get(longer).R_min];
            const far=computed.get(longer), near=computed.get(shorter);
            const ratio=div(far.tangent,near.tangent);
            const gap=mul(1000000,sub(1,ratio));
            const fixed_ratio=div(far.fixed,near.fixed);
            const fixed_gap=mul(1000000,sub(1,fixed_ratio));
            check(inside(gap,0,2) && inside(fixed_gap,0,2),'zero or unexpected paired deficit');
            grow(pairs,[i,i+50,label].join(','),{gap,ratio,fixed_gap,fixed_ratio});
        }
    }
    check(flights.size===305 && pairs.size===140,'result count');
    function output(map) {
        const cols=Object.keys(map.values().next().value);
        const lines=['start_tick,stop_tick,family,'+cols.flatMap(k=>[k+'_lo',k+'_hi']).join(',')];
        const sortkey=k=>Number(k.split(',')[0])*1e5+Number(k.split(',')[1])*10+order.indexOf(k.split(',')[2]);
        for (const k of [...map.keys()].sort((a,b)=>sortkey(a)-sortkey(b))) {
            const data=map.get(k);
            lines.push(k+','+cols.flatMap(col=>[decimal(data[col]),decimal(data[col],true)]).join(','));
        }
        return lines.join('\n')+'\n';
    }
    return {flight:output(flights), paired:output(pairs)};
}

// Floating diagnostics below are separate from the integer bounds.
function close(x,y,tol,label) { check(Math.abs(x-y)<tol,label+': '+x+' vs '+y); }
function simpson(f,n) {
    let s=f(0)+f(1);
    for(let i=1;i<n;i++) s+=(i%2?4:2)*f(i/n);
    return s/(3*n);
}
function angleCheck() {
    // Static Schwarzschild-AdS shell. Independent quadrature at fixed turning depth.
    const a=4.6,M=9.44,U=1/a,B=Math.sqrt(1+U*U-M*U**4);
    const A=a*(U*U-2*M*U**4)/B;
    check(A>0 && A<.034 && B>1 && B<1.03,'static junction');
    const coef=[1,2*A,1-6*M*U**2,-4*M*U*B,-M*B**2];
    function G(y){return 1+y*(coef[1]+y*(coef[2]+y*(coef[3]+y*coef[4])));}
    function integrate(d,n) {
        const K=Math.sqrt(G(d));
        function weight(u) {
            const y=d*(1-u*u);
            // (G(d)-G(y))/(d-y), stable up to the turning point.
            const v=coef[1]+coef[2]*(d+y)+coef[3]*(d*d+d*y+y*y)+coef[4]*(d+y)*(d*d+y*y);
            return 4*Math.sqrt(d/v);
        }
        const theta=simpson(weight,n);
        const ell=simpson(u=>weight(u)*K/G(d*(1-u*u)),n);
        return {theta,ell,ratio:1/K};
    }
    function sample(ell,n) {
        let lo=0,hi=.0001;
        check(integrate(hi,n).ell>ell,'root bracket');
        for(let j=0;j<55;j++){
            const mid=(lo+hi)/2;
            if(integrate(mid,n).ell<ell) lo=mid; else hi=mid;
        }
        const p=integrate((lo+hi)/2,n);
        close(p.ell,ell,1e-13,'elapsed angle');
        return p;
    }
    const near=sample(.1/4.7,512),far=sample(.5/4.7,512);
    for(const p of [near,far]){
        const e=p.ell,d=.0001;
        const der=(sample(e+d,256).theta-sample(e-d,256).theta)/(2*d);
        close(der*p.ratio,1,2e-11,'arrival derivative');
        close(sample(e,128).theta,p.theta,1e-13,'static refinement');
        check(p.theta>p.ell && p.ratio<1,'static transversality');
    }
    const delta=1e6*(1-far.ratio/near.ratio);
    return [near.theta-near.ell,far.theta-far.ell,delta];
}
// Off-diagonal Neumann trace for a flat four-ball at angle pi/2.
// Numerically Euler-sum the alternating angular series with fixed-point BigInts.
function sphere(x,m) {
    const B=10n**BigInt(Math.ceil(.44*x)+100), Z=BigInt(x*x)*B*B;
    let f=0n,S=0n,W=0n,c=1n;
    for(let n=4*m;n>0;--n) {
        f=Z/(2n*(BigInt(2*n+2)*B+f));
        if(n<2*m && n%2){
            const k=(n-1)/2, P=BigInt(n)*B*B/(BigInt(n-1)*B+f);
            W+=c;
            S+=(k%2?-W:W)*P;
            c=c*BigInt(k+1)/BigInt(m-k);
        }
    }
    S>>=BigInt(m);
    let e=0n,j=1n;
    for(let t=B;t;t/=j++) e+=t;
    for(let i=1;i<x;i*=2) e=e*e/B;
    let h=1,t=1;
    for(let k=1;k<=16;k++){
        t*=(4-(2*k-1)**2)/(8*k*x);
        h+=t;
    }
    return 4*(Number(S*e*10n**16n/(B*B))*1e-16)/(Math.sqrt(Math.PI*x/2)*h);
}
function slabCheck() {
    for(const u of [.01,.1,.4,.8]) {
        const x=1+u;
        const exact=x*Math.sqrt(x*x-1)-Math.acosh(x);
        const stable=4*Math.SQRT2*u**1.5*simpson(z=>z*z*Math.sqrt(1+u*z*z/2),512);
        const lead=4*Math.SQRT2*u**1.5/3;
        close(exact,stable,2e-11,'flat slab');
        check(exact/lead>1 && exact/lead<1+3*u/20,'slab error bound');
    }
}
// First image of a flat Neumann slab. Bounds on the local ratio at a finite time.
function tensorSlab() {
    const mu='0.0002', b2=sub(1,sq(mu));
    function trial(u) {
        check(inside(u,0,'0.000001') && inside(sub(sq(add(1,u)),1),0,mul(8,sq(mu))),'image separation');
        function H(m,k) {
            const a=3+2*k,c=2*m+1-2*k;
            let term=I(1),sum=term;
            for(let j=0;j<5;j++) {
                term=div(mul(term,u,a+2*j,1+2*k-2*j),4*(c+2*j)*(j+1));
                sum=add(sum,term);
            }
            // Geometric tail from j=6 is below 10^-30.
            // Use one representable 10^-24 unit for the tail on each side.
            return add(sum,[-1n,1n]);
        }
        const z=div(u,b2);
        const cross=sub(H(6,3),div(mul(8,z,H(6,2)),7));
        const plus=add(sub(H(7,4),div(mul(16,z,H(7,3)),7)),div(mul(8,sq(z),H(7,2)),21));
        const bias=mul(1000000,sub(div(plus,cross),1));
        return [decimal(bias),decimal(bias,true)];
    }
    const x=trial('0.00000010'), y=trial('0.00000015');
    check(inside(span(...x),'0.01428','0.01429') && inside(span(...y),'0.02142','0.02143'),'tensor slab drift');
    return [x,y];
}

function verify(csv) {
    const overlap=cut(span(1,4),span(2,5));
    check(overlap[0]===2n*unit && overlap[1]===4n*unit,'interval intersection');
    const out=enclose(csv);
    const all=parse(out.paired);
    const starts=[];
    for(let t=100;t<=370;t+=10) {
        const rows=all.filter(r=>Number(r.start_tick)===t);
        check(rows.length===5 && rows.every((r,j)=>r.family===order[j]),'checkpoint order');
        const separated=rows.slice(1).every((r,j)=>I(r.fixed_gap_lo)[0]>I(rows[j].fixed_gap_hi)[1]);
        if(separated) starts.push(t);
    }
    check(starts.length===10 && starts.every((t,j)=>t===280+10*j),'separation scan');
    const p=all.filter(r=>r.start_tick==='340');
    for(let i=0;i<p.length;i++) {
        check(inside(span(p[i].fixed_gap_lo,p[i].fixed_gap_hi),'0.15','1.19'),'positive deficit');
        if(i>0) check(inside(sub(p[i].fixed_gap_lo,p[i-1].fixed_gap_hi),'0.0415',2),'family separation');
    }
    check(inside(sub(p[3].fixed_gap_lo,p[1].fixed_gap_hi),'0.16',2),'opposite signs');
    const near=parse(out.flight).filter(r=>r.start_tick==='340' && r.stop_tick==='350');
    check(near.length===5 && near.every(r=>inside(span(r.lead_nano_lo,r.lead_nano_hi),'0.21','1.49')),'lead');
    const staticResult=angleCheck();
    slabCheck();
    const modes=[];
    for(let x=32;x<=1024;x*=2) {
        const r=sphere(x,2*x+120);
        close(r,sphere(x,3*x+120),1e-9,'ball convergence');
        check(r>4 && (x===32||r<modes[modes.length-1]),'ball trend');
        modes.push(r);
    }
    close(modes[5],4.0317033311,1e-8,'ball reference');
    return {out,staticResult,modes,drift:tensorSlab()};
}

if (require.main===module) {
    const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
    const raw=fs.readFileSync(path.join(__dirname,'../HDBLAST_ECHO_GEOMETRY_20261213/windows.csv'));
    const fingerprint=crypto.createHash('sha1').update('blob '+raw.length+'\0').update(raw).digest('hex');
    check(fingerprint==='465a7b6cc85697494279bb689e91db0980e30631','prior Git blob');
    const {out,staticResult,modes,drift}=verify(raw.toString('utf8'));
    for(const tag of ['flight','paired']) {
        const expected=fs.readFileSync(path.join(__dirname,tag+'.csv'),'utf8');
        check(expected===out[tag],tag+' mismatch');
    }
    console.log('Replayed 3416 windows and 140 paired ranges. Four slab checks passed.');
    console.log('Static control, near and far angular gains, paired deficit in ppm',staticResult);
    console.log('Finite tensor slab ratio drifts in ppm',drift);
    console.log('Neumann ball vs free trace at 32,64,128,256,512,1024',modes);
}
