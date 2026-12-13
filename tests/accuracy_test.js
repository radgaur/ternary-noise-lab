const fs=require('fs');
const L=new Function(fs.readFileSync(require('path').join(__dirname,'..','src','physics.js'),'utf8')+';return {Qf};')(); const {Qf}=L;
function g(){let u=0;while(!u)u=Math.random();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*Math.random());}
// --- Test A: second gate shape (arctan / rational, slower tails than tanh) and a clipped linear ramp
const shapes={
 arctan:(z)=>0.5+Math.atan(z)/Math.PI,
 ramp:(z)=>Math.min(1,Math.max(0,0.5+z/2)),
};
function vtc(shape,M,G,u){const s=shapes[shape]; const raw=v=>M===2?1-s(G*(v-0.5)):1-0.5*(s(G*(v-0.25))+s(G*(v-0.75))); const a=raw(0),b=raw(1); return (raw(u)-b)/(a-b);}
function stage(shape,M,G,sig,T){const lv=M===2?[0,1]:[0,0.5,1]; let f=0; for(let i=0;i<T;i++){const k=(Math.random()*M)|0; const v=vtc(shape,M,G,lv[k]+sig*g()); const want=M-1-k; const dec=M===2?(v>0.5?1:0):(v<0.25?0:v>0.75?2:1); if(dec!==want) f++;} return f/T;}
for(const sh of ['arctan','ramp']) for(const [M,G,sig] of [[2,20,0.14],[2,20,0.17],[3,40,0.07],[3,40,0.085]]){
  const mc=stage(sh,M,G,sig,300000), fac=2*(M-1)/M, gap=fac*Qf((M===2?0.5:0.25)/sig), se=Math.sqrt(gap*(1-gap)/300000);
  console.log(`${sh} M${M} sig ${sig}: MC ${mc.toExponential(2)} gap-formula ${gap.toExponential(2)} z=${((mc-gap)/se).toFixed(1)}`);}
// --- Test B: importance sampling at very low error rates (single decision, mean-shift to the threshold)
for(const [M,x] of [[2,7.0345],[3,7.0],[2,8.5],[4,7.5]]){ // x = margin in sigma
  const N=400000; let acc=0; const fac=2*(M-1)/M;
  for(let i=0;i<N;i++){ // pick symbol, sample noise shifted by x towards nearest threshold, weight by likelihood ratio
    const k=(Math.random()*M)|0; const inner=(k>0&&k<M-1); const dir=inner?(Math.random()<0.5?1:-1):(k===0?1:-1);
    const n=x+g(); const w=Math.exp(-x*n+x*x/2); // weight for shift x
    let err = n>x; // crosses the threshold on that side (in sigma units, threshold at distance x)
    acc+= err? w*(inner?2:1) : 0; }
  const est=acc/N, th=fac*Qf(x); console.log(`IS M${M} x=${x}: estimate ${est.toExponential(3)} formula ${th.toExponential(3)} ratio ${(est/th).toFixed(3)}`); }
