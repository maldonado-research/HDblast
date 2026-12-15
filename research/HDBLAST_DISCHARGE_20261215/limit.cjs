'use strict';
function integrate(f,v0,M0,u0,steps,v1) {
  let M=M0,u=u0;
  const h=(v1-v0)/steps;
  for(let i=0;i<steps;i++){
    const v=v0+i*h;
    const [a,b]=f(v,M,u);
    const [c,d]=f(v+h/2,M+h*a/2,u+h*b/2);
    const [e,g]=f(v+h/2,M+h*c/2,u+h*d/2);
    const [k,l]=f(v+h,M+h*e,u+h*g);
    M+=h*(a+2*c+2*e+k)/6;
    u+=h*(b+2*d+2*g+l)/6;
  }
  return [M,u];
}
function universal(v,n) {
  const M=v*v*(1-4*v**3/15+2*v**6/45);
  const s=2*v**3/3+2*v**6/45+2*v**9/2025;
  return integrate((x,y,t)=>[2*x*Math.exp(-t),2*x**3/Math.sqrt(y)],v,M,s,n,5)[0];
}
function action(R,beta,step) {
  const W=beta*R**2,E0=(1-beta)*R**2;
  const phase=Math.asin(Math.sqrt((1-2*beta)/(3*(1-beta))));
  function rhs(phi,lnx,J) {
    const y=Math.sqrt(J*Math.exp(-3*lnx)+W*Math.exp(-4*lnx));
    const a=y/(1-1.5*y*Math.sin(2*phi));
    return [a,3*a*J*Math.cos(2*phi)];
  }
  const end=phase+1000;
  const [l,j]=integrate(rhs,phase,0,E0,Math.round(1000/step),end);
  const E=j*Math.exp(-3*l),rad=W*Math.exp(-4*l),y=Math.sqrt(E+rad);
  const u2=E*Math.sin(end)**2;
  const F=j*(1-1.5*y*Math.sin(2*end))-Math.exp(3*l)*(2.25*u2**2+3*rad*u2);
  const high=2*E0*(1-1.5*R*Math.sin(2*phase))/(2-3*R);
  return [F,F+5.25*high*y*y];
}
function limit(rows) {
  const M=universal(.01,20000), M2=universal(.02,10000);
  if(!(Math.abs(M-M2)<1e-8 && Math.abs(M-1.0872328583)<1e-8)) throw Error('coefficient');
  const B=(4/7)*10.75*(10.75/106.75)**(1/3);
  const examples=rows.filter(t=>t.drag===.30 && t.stretch===1 && t.rate===.01 && [1/3,.55].includes(t.q0));
  if(examples.length!==2) throw Error('sample');
  for(const [i,r] of examples.entries()){
    const R=r.H_end_over_mass;
    const beta=r.delta*r.visible_gain/(B+r.delta*r.visible_gain);
    const [lo,hi]=action(R,beta,.01);
    const [lower]=action(R,beta,.02);
    const C=J=>B*beta*R**2/(J**(4/3)*M);
    const ref=[1.98355,1.85176][i];
    if(!(Math.abs(lo-lower)<1e-8 && hi>lo && Math.abs(C(hi)-ref)<.0001 &&
         Math.abs(C(lo)-ref)<.0001)) throw Error('no-decay limit');
    console.log('Initial charge, scaled limit range before discretization error:',r.q0,C(hi),C(lo));
  }
  return M;
}
if(typeof module!=='undefined') module.exports=limit;
