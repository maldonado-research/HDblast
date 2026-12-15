'use strict';
// No external packages. Run from this directory with node replay.cjs.
const NU = (4/7)*10.75*(10.75/106.75)**(1/3);
const gamma = (106.75/(45*Math.PI**2*1000))**.25;
const P = v => gamma * v**.75;
const h = s => s**(4/3);
const energy = (s,Q) => h(s)*(1+2*(Q/s)**2);
const Tu = (s,Q) => (4/3)*s**(1/3)*(1-(Q/s)**2);
const Tv = v => (4/3)*v**.25/gamma;
const N = b => NU*b/(1-b);
const H = d => d/(NU+d);
const check = (ok,msg) => { if(!ok) throw Error(msg); };
const close = (x,y,tol=2e-10) => check(Math.abs(x-y)<tol,'Mismatch '+x+' vs '+y);

function root(f,a,b) {
  check(f(a)*f(b)<=0,'Invalid bracket '+[a,b,f(a),f(b)]);
  for(let i=0;i<82;i++) {
    const m = (a+b)/2;
    if(f(m)===0) return m;
    if((f(m)>0)===(f(a)>0)) a=m; else b=m;
  }
  return (a+b)/2;
}

function initial(row) {
  const beta = row.beta_end, t = row.t_end;
  const S = (beta/(1+2*t))**.75, Q = Math.sqrt(t)*S;
  check(beta>0 && beta<1 && t>0 && t<1,'Invalid initial state');
  close(energy(S,Q), beta);
  close(N(beta),row.delta_exit);
  const sc = root(s=>energy(s,Q)+(gamma*.75*Tu(s,Q))**4-beta,Q,S);
  const vc = (gamma*.75*Tu(sc,Q))**4;
  const barrier = sc+P(vc);
  close(Tv(vc), Tu(sc,Q));
  check(barrier>S && vc>0 && vc<beta, 'First contact');
  check(barrier>P(beta) && beta/h(barrier-P(beta))<3,'Charge domain');
  return {beta,S,Q,sc,vc,barrier};
}

// Smallest b on the increasing part of s_hidden + s_visible.
function neutral(pool,required) {
  if(P(pool)>=required) return 0;
  const high=pool/(1+gamma**4);
  return root(b=>b**.75+P(pool-b)-required,0,high);
}

// Strict retention. The t=1 endpoint is the formal extremal limit.
function held({beta,S,Q}) {
  const margin = s=>s+P(1-energy(s,Q))-S;
  const limit=margin(Q)>=0?Q:root(margin,Q,S);
  const b=energy(limit,Q);
  check(b<=beta+1e-13 && margin(limit)>-1e-12,'Retention');
  return {b,t:(Q/limit)**2};
}

// Relaxed endpoint test, with no restriction on timing or work input.
function minLoss({beta,S,Q},b) {
  if(b>=beta) return 0;
  const a=Math.max(0,S-P(1-b));
  if(a>b**.75) return null;
  const s=Math.max(a,(b/3)**.75);
  const q=Math.sqrt(Math.max(0,(b/h(s)-1)/2));
  const kept=Math.min(Q,s*q);
  close(energy(s,q*s),b);
  check(q<=1+1e-12 && s+P(1-b)>=S-1e-13,'Inverse charge');
  return 1-kept/Q;
}

function floor(row) {
  const I=initial(row);
  const {beta,S,Q,sc,vc,barrier}=I;
  const pooled=neutral(1,S);
  close(N(pooled),row.joint_delta_floor);
  const joint=neutral(1,barrier);
  const passive=neutral(beta,barrier);
  const early=neutral(1,S+P(1-beta));
  const fixed=held(I);
  check(pooled<=joint && joint<=passive && passive<=early && early<=beta,'Floor ordering');
  check(joint<=fixed.b+1e-10 && passive<beta-vc,'Charge and timing');
  return {vc,entropy_cost:barrier-S,pooled:N(pooled),coupled:N(joint),passive:N(passive),
          scalar_first:N(early),charge_held:N(fixed.b),final_t_held:fixed.t,isolated:N(beta)};
}

// On the coupled part, ds = -lambda dP(v) after first thermal contact.
// No independent heat is deposited before the coupled part ends.
function track(I,lambda,bTarget) {
  const {beta,S,Q,sc,vc,barrier}=I;
  const entropy = v=>sc-lambda*(P(v)-P(vc));
  const split=root(v=>h(entropy(v))+v-beta,vc,beta);
  const vStop=bTarget>=beta-split?split:
             (vc**.75+(sc-bTarget**.75)/(lambda*gamma))**(4/3);
  const work=Math.max(0,h(entropy(vStop))+vStop-beta);
  check(work<=1-beta+1e-10 && vStop>=split-1e-11, 'Feasible schedule');
  let lastQ=Q, lastW=0, sigma=barrier;
  // Verify both segments including the early part near first contact.
  for(let part=0;part<2;part++) {
    for(let j=0;j<=512;j++) {
      const r=(j/512)**2;
      const v=part===0?vc+(split-vc)*r:split+(vStop-split)*r;
      const s=entropy(v);
      const q=part===0?Math.sqrt(Math.max(0,((beta-v)/h(s)-1)/2)):0;
      const b=energy(s,q*s);
      const w=part===0?0:v+b-beta;
      const c=1-beta-w;
      close(b+v+c,1);
      close(s+P(v)-barrier,(1-lambda)*(P(v)-P(vc)));
      check(q<1 && q*s<=lastQ+1e-9 && c>=-1e-10 && w>=lastW-1e-10,'Path');
      check(s+P(v)>=sigma-1e-10 && Tv(v)>=Tu(s,q*s)-1e-9,'Entropy or temperatures');
      lastQ=q*s; lastW=w; sigma=s+P(v);
    }
  }
  close(work,lastW);
  close(h(entropy(vStop)),Math.min(bTarget,beta-split));
  check(sigma>=S,'Net entropy');
  return work/(1-beta);
}

function target(row,d) {
  const I=initial(row);
  const {beta,S,Q,barrier,vc,sc}=I;
  const b=H(d);
  const charge_loss=minLoss(I,b);
  const needs=(Math.max(0,barrier-b**.75)/gamma)**(4/3);
  const min_work=beta<=b?0:Math.max(0,(needs-beta+b)/(1-beta));
  const feasible=min_work<=1;
  const denominator=P(1-b)-P(vc);
  const lambda_min=beta<=b?0:Math.max(0,(sc-b**.75)/denominator);
  check((lambda_min<=1)===feasible,'Threshold');
  const passive=neutral(beta,barrier);
  check((min_work===0)===(b>=passive),'Passive boundary');
  if(b<beta && feasible) {
    close(track(I,1,b),min_work);
    if(b<passive) {
      close(track(I,lambda_min,b),1);
      const available=beta+min_work*(1-beta);
      close(neutral(available,barrier),b);
    }
  }
  const w90=b>=beta?0:(lambda_min<=.90?track(I,.90,b):null);
  // Scalar entropy-production bound. Zero on the coupled work fraction.
  return {target:d,charge_loss,possible:Number(feasible),
          work_fraction:feasible?min_work:null,lambda_min:feasible?lambda_min:null,work_at_90:w90};
}

function parse(csv) {
  const [line,...body]=csv.trim().split(/\r?\n/);
  const keys=line.split(',');
  return body.map(r=>{
    const values=r.split(',');
    check(values.length===keys.length,'CSV width');
    return Object.fromEntries(keys.map((k,i)=>[k,k==='case'?values[i]:Number(values[i])]));
  });
}
function compute(base,changes) {
  const rows=[...parse(base).map(r=>({q_initial:1/3,...r})),...parse(changes)];
  check(rows.length===45,'History count');
  const floors=[],targets=[];
  for(const r of rows) {
    const meta={case:r.case,stretch:r.stretch,drag:r.g,q0:r.q_initial,beta:r.beta_end,t:r.t_end};
    floors.push({...meta,...floor(r)});
    for(const d of [.10,.20]) targets.push({...meta,...target(r,d)});
  }
  const high=floors.filter(r=>r.drag===.30);
  check(high.length===40 && high.every(r=>r.beta>=.195 && r.passive>.20),'Strong drag');
  for(const [d,count] of [[.1,10],[.2,30]]) {
    const set=targets.filter(r=>r.drag===.30 && r.target===d && r.possible);
    check(set.length===count && set.every(r=>r.charge_loss>(d===.1?.727:.534)),'Targets');
  }
  return {floors,targets};
}

function csvText(rows) {
  const keys=Object.keys(rows[0]);
  const fmt=x=>x===null?'':(typeof x==='string'?x:Number(x.toPrecision(12)));
  return [keys.join(','),...rows.map(r=>keys.map(k=>fmt(r[k])).join(','))].join('\n')+'\n';
}

function verifySite(result,html) {
  const blocks=html.split('<figure class="f').slice(1).map(x=>x.split('</figure>')[0]);
  const qs=[1/3,.35,.375,.4,.45,.5,.55,.6];
  check(blocks.length===qs.length,'Page panels');
  function label(rows,k,d,pct=false) {
    const vals=rows.map(r=>r[k]).filter(x=>x!=null);
    if(!vals.length) return 'Infeasible';
    const edge=n=>(n*(pct?100:1)).toFixed(d);
    let out=edge(Math.min(...vals));
    if(vals.length>1) out+='–'+edge(Math.max(...vals));
    return out+(pct?'%':'')+(vals.length<5?' ('+vals.length+' of 5)':'');
  }
  for(const [i,q] of qs.entries()){
    const b=blocks[i];
    check(b.startsWith(i+'">') && html.includes('#s'+i+':checked~figure.f'+i+'{display:block}')
          && html.includes('for="s'+i+'"') && html.includes('id="s'+i+'"'),'Labels');
    const select=r=>r.drag===.30 && r.q0===q;
    const f=result.floors.filter(select);
    check(f.length===5,'Sample size');
    const values=[...b.matchAll(/class="num">([^<]+)/g)].map(m=>m[1]);
    const bars=[...b.matchAll(/style="width:([0-9.]+)%"/g)].map(m=>Number(m[1]));
    for(const [j,k] of ['coupled','passive','scalar_first','charge_held','isolated'].entries()) {
      check(values[j]===label(f,k,4),'Page range');
      close(bars[j],125*Math.min(...f.map(r=>r[k])),.000051);
    }
    const cells=[...b.matchAll(/<td [^>]*>([^<]+)/g)].map(m=>m[1]);
    const expected=[];
    for(const d of [.10,.20]){
      const t=result.targets.filter(r=>select(r)&&r.target===d);
      expected.push(d.toFixed(2),...['charge_loss','work_fraction','work_at_90'].map(k=>label(t,k,1,true)));
    }
    check(cells.join('|')===expected.join('|'),'Page target table');
  }
  return true;
}

function main() {
  const fs=require('node:fs');
  const crypto=require('node:crypto');
  const path=require('node:path');
  require('./certificate.cjs')();
  const files=['remap.csv','variation.csv'].map((name,i)=>{
    const buffer=fs.readFileSync(path.join(__dirname,'../HDBLAST_THERMAL_BATH_20261215',name));
    check(crypto.createHash('sha256').update(buffer).digest('hex')===[
      'ff2c4e7fd1a55eda9e1cb69c520860fb7c1e204d409081662fa0368f64a6ddf4',
      '8589065d0a7d3dd5c1487c7acd1536ce510155548624f37678520c65c0c71c36'
    ][i],name);
    return buffer.toString('utf8');
  });
  const result=compute(...files);
  const inputs=['match.csv','retimed.csv'].flatMap((name,i)=>{
    const buffer=fs.readFileSync(path.join(__dirname,'../HDBLAST_SCALAR_POWER_20261214',name));
    check(crypto.createHash('sha256').update(buffer).digest('hex')===[
      '39ae8f0c4ed99f9894137c3fa49fe19e525bc69b218ddde158baac51e2308626',
      '0c02af56d0a2db2cad7bcbe401a77a2a14abb69d942cf5fcf582fa59a5eb6b39'
    ][i],name);
    return parse(buffer.toString('utf8'));
  });
  result.delayed=require('./delayed.cjs')(files.flatMap(parse),inputs);
  console.log('Small-width coefficient',require('./limit.cjs')(result.delayed));
  const site=fs.readFileSync(path.join(__dirname,'../../site/discharge/index.html'),'utf8');
  for(const d of [.01,.03,.10]) {
    const selected=result.delayed.filter(a=>a.rate===d && a.drag===.30).map(a=>a.delta);
    const summary=Math.min(...selected).toFixed(4)+'–'+Math.max(...selected).toFixed(4);
    check(site.includes(summary),'Late decay range '+summary);
  }
  verifySite(result,site);
  for(const [name,rows] of Object.entries(result)) {
    const expected=fs.readFileSync(path.join(__dirname,name+'.csv'),'utf8').trim().split(/\r?\n/);
    const computed=csvText(rows).trim().split('\n');
    check(expected.length===computed.length && expected[0]===computed[0], name+' format');
    for(let i=1;i<expected.length;i++) {
      const a=expected[i].split(','), b=computed[i].split(',');
      check(a.length===b.length,name+' columns');
      for(let j=0;j<b.length;j++) {
        if(a[j]===b[j]) continue;
        check(j>0 && a[j]!=='' && b[j]!=='',name+' missing field');
        close(Number(a[j]),Number(b[j]),name==='delayed'?1e-7*Math.abs(Number(b[j])):1e-10);
      }
    }
    console.log('Reproduced',rows.length,name);
  }
  close(N(neutral(.195,(.195/3)**.75)),.13682868547259344);
  close(N(neutral(.195,(.195/2.02)**.75)),.24360073660771675);
  close(N(neutral(1,.195**.75)),.3191568337326429);
  console.log('Charge inequalities, local paths and history checks passed.');
}
if(typeof require!=='undefined' && require.main===module) main();
