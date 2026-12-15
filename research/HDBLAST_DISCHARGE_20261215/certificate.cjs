'use strict';
// Exact rational checks for the two supporting lines in charge.md.
function certify() {
  function ok(x) { if (!x) throw Error('Failed rational inequality'); }
  const q=(n,m=1)=>[BigInt(n),BigInt(m)];
  const add=([a,b],[c,d])=>[a*d+c*b,b*d];
  const sub=([a,b],[c,d])=>[a*d-c*b,b*d];
  const mul=(...xs)=>xs.reduce(([a,b],[c,d])=>[a*c,b*d]);
  function div([a,b],[c,d]) {ok(c>0n && d>0n); return [a*d,b*c];}
  const pow=([a,b],n)=>[a**BigInt(n), b**BigInt(n)];
  const lt=(x,y)=>sub(x,y)[0]<0n;
  const one=q(1),two=q(2),three=q(3),zero=q(0);
  const b=q(195,1000),lo=q(3,100);
  const B3=mul(pow(q(43,7),3),q(43,427));
  const Bup=q(2857923563,1e9);
  ok(lt(B3,pow(Bup,3)));
  // The elementary lower bound pi > 3.14159265 is the only input about pi.
  const gamma4=div(q(427,180000),pow(q(314159265,1e8),2));
  for(const [d,r,u,v,w,M] of [
    [q(1,5),q(466,1000),q(6540386,1e8),q(41049316,1e8),q(57238126,1e8),q(13,100)],
    [q(1,10),q(273,1000),q(3380750,1e8),q(33239156,1e8),q(54068745,1e8),q(83,1000)]
  ]) {
    const lower=div(d,add(Bup,d));
    const g=sub(pow(w,3),pow(v,3));
    ok(lt(pow(div(mul(d,sub(one,u)),u),3),B3)); // h < u
    ok(lt(zero,g) && lt(mul(gamma4,pow(sub(one,lower),3)),pow(g,4)));
    ok(lt(pow(lo,4),pow(div(lower,three),3)) && lt(pow(u,3),pow(M,4)));
    ok(lt(pow(div(b,three),3),pow(add(lo,g),4)));
    ok(lt(pow(add(M,g),4),pow(b,3)));
    ok(lt(mul(pow(r,2),q(8,3)),two)); // Strict concavity
    const W=(E,a)=>sub(mul(E,pow(a,2)),pow(a,6));
    const slope=(E,a)=>sub(div(mul(two,E),mul(three,a)),mul(two,pow(a,3)));
    const A=sub(W(u,v),mul(pow(r,2),W(b,w)));
    const D=sub(slope(u,v),mul(pow(r,2),slope(b,w)));
    ok(lt(lo,pow(v,3)) && lt(pow(v,3),M));
    ok(lt(zero,D) && lt(add(A,mul(D,sub(M,pow(v,3)))),zero));
  }
  return true;
}
if(typeof module!=='undefined') module.exports=certify;
