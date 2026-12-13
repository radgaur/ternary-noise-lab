const fs=require('fs');
const P=new Function(fs.readFileSync(require('path').join(__dirname,'..','src','physics.js'),'utf8')+';return {Qf,Qinv,geom,lossGain,noiseParts,infoRate,reqSwing,evalSys,evaluate,matrix,swingRatio,stageError,chainFail,elasticities,KB};')();
let fails=0;
const chk=(n,got,want,tol)=>{const rel=Math.abs(got-want)/Math.max(Math.abs(want),1e-300);const ok=rel<=tol;if(!ok)fails++;console.log(ok?'PASS':'FAIL',n,got,want,'rel',rel.toExponential(2));};
// 1 Q values
chk('Q(1)',P.Qf(1),0.15865525,1e-6); chk('Q(6)',P.Qf(6),9.8658765e-10,1e-5);
// 2 Johnson
chk('Johnson 50ohm',Math.sqrt(4*P.KB*300*50*1e9),2.8786e-5,1e-3);
// 3 geometry: equal power
for(const M of [2,3,4]){const g=P.geom(M,'avg');chk('avg power M='+M,g.delta*g.delta*(M*M-1)/12,0.25,1e-12);}
chk('peak spacing M=3',P.geom(3,'peak').delta,0.5,1e-12); chk('factor M=3',P.geom(3,'peak').factor,4/3,1e-12);
// 4 info rate
chk('info M=2 at x=3 vs 1-H2',P.infoRate(2,3),1-(()=>{const p=P.Qf(3);return -(p*Math.log2(p)+(1-p)*Math.log2(1-p));})(),1e-9);
chk('info M=3 large x',P.infoRate(3,20),Math.log2(3),1e-9); chk('info M=4 large x',P.infoRate(4,20),2,1e-9);
console.log('info M=3 x=0.01',P.infoRate(3,0.01),'(should be near 0)');
// 5 TEXTBOOK RULE: PAM-4 beats NRZ when insertion-loss difference over an octave exceeds 20log10(3)=9.54 dB
// (TAMU ECEN689 lecture; noise assumed unchanged, no interference). Find break-even by bisection on gain ratio.
const p0={T:300,R:50,en:2,I:1e-9,ki:0,V:0.5,la:0,lb:0,tgt:12,bwFixed:true,Rb:56e9,Mt:4,power:'peak',rate:'bit'};
const B=28e9;
const g2=P.geom(2,'peak'),g4=P.geom(4,'peak');
function ratio(dL){ // NRZ gain 1, PAM4 gain 10^(dL/20) (PAM4 has dL dB LESS loss)
  const a=P.reqSwing(p0,g2,B,1).Vreq,b=P.reqSwing(p0,g4,B,Math.pow(10,dL/20)).Vreq; return b/a;}
let lo=0,hi=30; for(let i=0;i<60;i++){const m=(lo+hi)/2; if(ratio(m)>1) lo=m; else hi=m;}
console.log('break-even loss advantage PAM4 vs NRZ (dB):',((lo+hi)/2).toFixed(3),'textbook 9.54 (target 1e-12 prefactor adds ~0.1)');
if(Math.abs((lo+hi)/2-9.54)>0.3){fails++;console.log('FAIL textbook rule');} else console.log('PASS textbook rule within 0.3 dB');
// 6 solver round trip with loss and interference
const q={T:300,R:1000,en:10,I:1e-5,ki:0.02,V:0.03,la:2,lb:0.3,tgt:9,bwFixed:false,Rb:28e9,Mt:3,power:'peak',rate:'bit'};
const ev=P.evaluate(q);
for(const k of ['b','t']){ if(!isFinite(ev[k].Vreq)){console.log(k,'no swing works; kmax',ev[k].kmax);continue;}
  const back=P.evaluate({...q,V:ev[k].Vreq})[k].ser; chk('round trip '+k,back,1e-9,1e-4);}
// 7 Monte Carlo (M=2,3,4)
function gauss(){let u=0;while(u===0)u=Math.random();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*Math.random());}
const mp={T:300,R:2e5,en:1,I:1e-9,ki:0,V:0.012,la:0,lb:0,tgt:9,bwFixed:false,Rb:1e9,power:'peak',rate:'bit'};
for(const M of [2,3,4]){ const e=P.evaluate({...mp,Mt:M===2?3:M})[M===2?'b':'t']; const s=e.n.tot,d=e.d,N=3e6; let err=0;
  for(let n=0;n<N;n++){const i=Math.floor(Math.random()*M),rx=(i-(M-1)/2)*d+s*gauss();let j=Math.round(rx/d+(M-1)/2);j=Math.max(0,Math.min(M-1,j));if(j!==i)err++;}
  const me=err/N,se=Math.sqrt(me*(1-me)/N),z=(me-e.ser)/se; console.log('MC M='+M,'theory',e.ser.toExponential(3),'meas',me.toExponential(3),'z',z.toFixed(2)); if(Math.abs(z)>4){fails++;console.log('FAIL MC');}}
// 8 elasticity sanity: margin elasticity wrt V is 1 when no interference
const el=P.elasticities({...q,ki:0},'b'); chk('elasticity V (ki=0)',el.V,1,1e-3);
console.log('elasticity T, R (thermal-dominated would be -0.5 each):',el.T.toFixed(3),el.R.toFixed(3));
// 9 margin translator
chk('stageError(7 sigma)',P.stageError(7,1),P.Qf(7),1e-12); chk('chain N=1',P.chainFail(1e-6,1),1e-6,1e-9);
console.log(fails?('FAILS: '+fails):'ALL PASS');
