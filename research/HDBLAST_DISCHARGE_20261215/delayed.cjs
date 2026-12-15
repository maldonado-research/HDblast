'use strict';
// Dimensionless post-acceleration comparison. Times are measured in inverse scalar masses.
const mass=.02, HC=1.973269804e-16, MPL=2.435e18, MPC=3.0856775814913673e22;
const Tnow=2.72548*8.617333262e-14, gv=106.75, pivot=.05;
const requireTrue=(state,detail)=>{if(!state)throw Error(detail)};
function start(r) {
  const beta=r.beta_end;
  // R_today / a_end in Mpc for the older sudden conversion.
  const radius=r.H_pivot*Math.exp(-r.remaining)/pivot;
  const theta=radius*MPC*Tnow/Math.sqrt(HC*MPL*r.L_m)*((43/11)/gv)**(1/3);
  const visible=gv*Math.PI**2*theta**4/180;
  const R=Math.sqrt(2*visible/(1-beta))/mass;
  const sine=Math.sqrt((1-2*beta)/(3*(1-beta)));
  const phase=Math.asin(sine);
  requireTrue(R>0 && R<1 && sine>0 && sine<1,'bad initial data');
  return {beta,R,phase};
}
// A=ln(a/a_end), phi=atan2(u,z), L=ln(rho_scalar/rho_scalar,end), D=visible comoving energy
// in units of the scalar energy at the end. E is a separate check from the total pressure.
function late(r,d,step,stop=36) {
  const {beta,R,phase}=start(r);
  const initial=beta/(1-beta);
  const y=[0,phase,0,0,1+initial];
  function rhs(y,out) {
    const [A,phi,L,D]=y;
    const C=Math.exp(4*A+L);
    const h=R*Math.exp(-2*A)*Math.sqrt((1-beta)*(C+D+initial));
    const u=Math.sin(phi), z=Math.cos(phi);
    out[0]=h;
    out[1]=1-(3*h+d)*u*z;
    out[2]=-2*(3*h+d)*u*u;
    out[3]=2*d*u*u*C;
    out[4]=h*(4-6*u*u)*C;
  }
  const [k1,k2,k3,k4,tmp]=Array.from({length:5},()=>new Float64Array(5));
  const steps=Math.ceil(stop/(step*d)),dt=stop/(d*steps);
  let check=0;
  for(let i=0;i<steps;i++){
    rhs(y,k1);
    for(let j=0;j<5;j++)tmp[j]=y[j]+dt*.5*k1[j];
    rhs(tmp,k2);
    for(let j=0;j<5;j++)tmp[j]=y[j]+dt*.5*k2[j];
    rhs(tmp,k3);
    for(let j=0;j<5;j++)tmp[j]=y[j]+dt*k3[j];
    rhs(tmp,k4);
    for(let j=0;j<5;j++)y[j]+=dt*(k1[j]+2*k2[j]+2*k3[j]+k4[j])/6;
    if(i%128===0 || i+1===steps){
      const err=(Math.exp(4*y[0]+y[2])+y[3]+initial)/y[4]-1;
      check=Math.max(check,Math.abs(err));
    }
  }
  const [A,phi,L,D]=y;
  const TL=mass*R*Math.sqrt((1-beta)*D)*Math.exp(-2*A);
  const temp=Math.sqrt(MPL*HC*TL/r.L_m)*(90/(gv*Math.PI**2))**.25;
  return {R,A,D,delta:r.delta_exit/D,temp,scalar_fraction:Math.exp(L+4*A)/D,check};
}

// Analytic bounds for the late-time integral and uncomputed tail.
function envelope(r,d,trial) {
  const {beta,R,phase}=start(r);
  const E=R*R*(1-beta), W=R*R*beta;
  const P=E*Math.cos(phase)*Math.sin(phase), D=3*R+d;
  requireTrue(D<2,'damping');
  const low=2*(E-D*P)/(2+D),high=2*(E-D*P)/(2-D);
  const M=Math.max(R,d), B=1.5*Math.sqrt(3*high+W);
  const tail=2*high*Math.exp(-36)*(1+B*37/d)**(2/3);
  const V=E*trial.D;
  const lo=(1-M/2)*low*(3*Math.sqrt(low)/d)**(2/3)*9/20+d*P;
  const hi=(1+M/2)*high*(1+B/d)**(2/3)+d*P;
  requireTrue(tail/V<1e-11 && lo<V && V+tail<hi,'tail or envelope');
  return tail/V;
}

function generateLate(rows) {
  const values=[];
  for(const r of rows) {
    for(const d of [.01,.03,.10]) {
      const a=late(r,d,.04), b=late(r,d,.02);
      requireTrue(Math.abs(a.D/b.D-1)<1e-6 && Math.abs(a.A-b.A)<1e-6,'resolution');
      requireTrue(b.check<1e-8 && b.scalar_fraction<1e-12,'energy');
      values.push({case:r.case,stretch:r.stretch,drag:r.g,q0:r.q_initial??1/3,
        rate:d,H_end_over_mass:b.R,expansion:b.A,visible_gain:b.D,delta:b.delta,
        relative_tail_bound:envelope(r,d,b),temperature_GeV:b.temp,K_new:r.K/Math.sqrt(b.D)});
    }
  }
  return values;
}

// Rebuild the pre-exit branch to locate each new crossing. No post-exit
// trajectory is used to set the scalar potential or bath normalization.
function earlier(r,match,gains,step) {
  const z0=Math.sqrt(2*.01272)-mass*(match.p-.0012*r.stretch-.000015);
  const w0=match.fluid, t0=(r.q_initial??1/3)**2;
  const H0=Math.sqrt(z0*z0+match.u**2+2*w0);
  const G=t=>t/(1+2*t)**1.5;
  const norm=match.g/(3*H0*G(t0));
  function state([z,u,l,t]) {
    const H=Math.sqrt(z*z+u*u+2*w0*Math.exp(l));
    const Q=norm*Math.exp(.5*l)*G(t);
    return [H,Q,w0*Math.exp(l)];
  }
  function f(y) {
    const [z,u,l,t]=y;
    const [H,Q,w]=state(y);
    const x=Math.sqrt(3*Q)*u/(2*Math.sqrt(w));
    const a=((1+2*t)*x-3*t)/(1-t);
    return [-mass*u/H,mass*z/H-3*u-2*Math.sqrt(3*Q*w)*a,4*(x*a-1),6*t*(1+2*t)/(1-t)*a*(1-x)];
  }
  function next(y,h) {
    const add=(k,d)=>y.map((v,i)=>v+k[i]*d);
    const a=f(y),b=f(add(a,h/2)),c=f(add(b,h/2)),d=f(add(c,h));
    return y.map((v,i)=>v+h*(a[i]+2*b[i]+2*c[i]+d[i])/6);
  }
  const n=Math.ceil(r.N_end/step), dt=r.N_end/n, output=[];
  let y=[z0,match.u,0,t0];
  const logk=r.N_pivot+Math.log(r.H_pivot);
  const targets=gains.map(g=>logk+.25*Math.log(g));
  for(let i=0;i<n;i++) {
    const t=i*dt, z=next(y,dt);
    const upper=t+dt+Math.log(state(z)[0]);
    for(let j=0;j<gains.length;j++) {
      if(output[j] || upper<targets[j]) continue;
      let l=0,h=dt;
      for(let it=0;it<40;it++) {
        const v=(l+h)/2;
        if(t+v+Math.log(state(next(y,v))[0])<targets[j]) l=v; else h=v;
      }
      const p=next(y,h);
      const [H,Q,w]=state(p);
      const ell=MPL*r.L_m/HC;
      const X=(4*w*ell*ell*(1-p[3])**4/(1000*(1+2*p[3])))**.25/(Math.PI*H);
      output[j]={pivot_N:t+h,remaining:r.N_end-(t+h),H_pivot:H,X_pivot:X,Q_pivot:Q};
    }
    y=z;
  }
  const [H,Q,w]=state(y);
  const {R,phase}=start(r);
  const error=Math.max(Math.abs(H/mass-R),Math.abs(Math.atan2(y[1],y[0])-phase),
        Math.abs(2*w/H**2-r.beta_end),Math.abs(y[3]-r.t_end));
  requireTrue(output.filter(Boolean).length===gains.length && error<1e-6,'endpoints '+error);
  requireTrue(Math.abs(output[0].pivot_N-r.N_pivot)<1e-6 &&
    Math.abs(output[0].X_pivot/r.X_pivot-1)<1e-6,'original crossing');
  return {error,output};
}

function locate(rows,inputs,values) {
  const result=[];
  for(const [i,r] of rows.entries()) {
    const match=inputs.filter(a=>a.n===7 && a.m===mass && a.g===r.g &&
         (a.stretch??1)===r.stretch && r.case===a.case);
    requireTrue(match.length===1,'match count');
    const tests=values.slice(i*3,i*3+3);
    const gains=[1,...tests.map(a=>a.visible_gain)];
    const coarse=earlier(r,match[0],gains,.025);
    const fine=earlier(r,match[0],gains,.0125);
    requireTrue(fine.error<2e-7,'refined history');
    for(const [j,test] of tests.entries()){
      const value=fine.output[j+1];
      for(const k in value)requireTrue(Math.abs(coarse.output[j+1][k]/value[k]-1)<1e-6,'crossing convergence');
      requireTrue(value.remaining<r.remaining,'shift');
      result.push({...test,...value});
    }
  }
  return result;
}
function delayed(rows,inputs) {
  const out=locate(rows,inputs,generateLate(rows));
  for(const [d,lo,hi] of [[.01,0,.10],[.03,.10,.20],[.10,.20,1]]) {
    const part=out.filter(t=>t.rate===d && t.drag===.30);
    requireTrue(part.length===40 && part.every(v=>v.delta>lo && v.delta<hi),'ranges');
  }
  return out;
}
if(typeof module!=='undefined') module.exports=delayed;
