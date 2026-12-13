const fs=require('fs');
const src=['physics.js','gates.js','energy.js'].map(f=>fs.readFileSync('/home/claude/'+f,'utf8')).join('\n');
const L=new Function(src+';return {matrix,evaluate,Qf,snm,peakGain,chainTrial,dynEnergy,KB};')();
const {Qf,KB}=L; const g=()=>{let u=0;while(!u)u=Math.random();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*Math.random());};
const out={};
// F1 link: lossy preset, required swing ratio ternary/binary per rule
const lp={T:300,R:50,Rb:56e9,en:2,I:1e-4,la:2,lb:0.3,ki:0.003,V:0.046,tgt:12,Mt:3,bwFixed:false,power:'peak',rate:'bit'};
out.F1={inputs:lp,rows:L.matrix(lp).map(r=>({rule:r.power+'/'+r.rate,Vb:r.e.b.Vreq,Vt:r.e.t.Vreq})),rows3b2t:L.matrix({...lp,code:'3b2t'}).map(r=>({rule:r.power+'/'+r.rate,Vb:r.e.b.Vreq,Vt:r.e.t.Vreq}))};
// F2 on-chip: errors per bit vs energy per bit, ideal gates, two noise cases
function sys(M,V,C,T,ks,sm,q,dual){const th=Math.sqrt(KB*T/C),s=Math.sqrt(th*th+(ks*V)**2+sm*sm),nm=q*V/(2*(M-1)),bits=Math.log2(M);return {pb:2*(M-1)/M*Qf(nm/s)/bits,Eb:L.dynEnergy(M,C,V,dual)/bits};}
out.F2={C:1e-15,T:300,cases:{}};
for(const [name,ks,sm,qb,qt] of [['thermal only, ideal gates',0,0,1,1],['2% supply, 20 mV mismatch (switching-gap margins)',0.02,0.02,1,1]]){ const c={};
  for(const [lab,M,dual,q] of [['binary',2,false,null],['ternary (one rail)',3,false,null],['ternary (VDD/2 rail)',3,true,null]]){ const pts=[]; for(let i=0;i<=300;i++){const V=Math.pow(10,-2+2.1*i/300); const r=sys(M,V,1e-15,300,ks,sm,M===2?qb:qt,dual); pts.push([r.Eb/(KB*300),r.pb]);} c[lab]=pts; }
  out.F2.cases[name]=c; }
// F3 per-stage error vs noise: SNM formula, gap formula, MC
out.F3={};
for(const [M,G] of [[2,20],[3,40]]){ const s=L.snm(M,G).nm, fac=2*(M-1)/M, gap=M===2?0.5:0.25, rows=[];
  for(const sig of (M===2?[0.10,0.12,0.14,0.17,0.2]:[0.05,0.06,0.07,0.085,0.1])){ const T=200000; let f=0; for(let i=0;i<T;i++) if(L.chainTrial(M,G,1,sig,0,g)) f++;
    rows.push({sigma:sig,mc:f/T,trials:T,snmFormula:fac*Qf(s/sig),gapFormula:fac*Qf(gap/sig)}); }
  out.F3[M]={G,peakGain:L.peakGain(M,G),snm:s,rows}; }
// F4 chain failure ratio vs gain, N=10
out.F4={N:10,rows:[]};
for(const [M,sig] of [[2,0.12],[3,0.07]]) for(const G of (M===2?[4,6,8,12,20,40]:[8,12,16,24,40,80])){ const T=40000; let f=0; for(let i=0;i<T;i++) if(L.chainTrial(M,G,10,sig,0,g)) f++;
  const fac=2*(M-1)/M,p=fac*Qf((M===2?0.5:0.25)/sig),ind=1-Math.pow(1-p,10); out.F4.rows.push({M,G,gain:L.peakGain(M,G),sigma:sig,mc:f/T,ind,ratio:(f/T)/ind}); }
// F5 published margins -> error per decision vs node capacitance (T=300K, thermal + optional mismatch)
const pubs=[{name:'CNFET STI, 0.9 V (IEEE Access 2022, SNM 140 mV)',M:3,VDD:0.9,snm:0.140},
            {name:'Reconfigurable inverter, ternary (59% of ideal; measured at 6 V, applied at 0.9 V)',M:3,VDD:0.9,snm:0.59*0.9/4},
            {name:'Reconfigurable inverter, binary (85% of ideal; measured at 6 V, applied at 0.9 V)',M:2,VDD:0.9,snm:0.85*0.9/2},
            {name:'Vertical heterojunction ternary (21% of ideal; measured at 20 V, applied at 0.9 V)',M:3,VDD:0.9,snm:0.21*0.9/4}];
out.F5={T:300,pubs:pubs.map(p=>({...p,curves:Object.fromEntries([0,0.02].map(sm=>[sm, Array.from({length:121},(_,i)=>{const C=Math.pow(10,-18+3.5*i/120), s=Math.sqrt(KB*300/C+sm*sm); return [C, 2*(p.M-1)/p.M*Qf(p.snm/s)];})]))}))};
// 3B2T coding check
out.code={bitsPerSymbolUncoded:Math.log2(3),bitsPerSymbol3B2T:1.5,rateLoss:1-1.5/Math.log2(3)};
out.meta={generated:new Date().toISOString(),modelVersion:'0.5'};
fs.writeFileSync('/home/claude/figs/figdata.json',JSON.stringify(out));
console.log('F1',out.F1.rows.map(r=>r.rule+' '+(r.Vt/r.Vb).toFixed(2)).join(' | '));
for(const M of [2,3]) console.log('F3 M'+M,out.F3[M].rows.map(r=>`s=${r.sigma} mc=${r.mc.toExponential(1)} gap=${r.gapFormula.toExponential(1)} snm=${r.snmFormula.toExponential(1)}`).join(' ; '));
console.log('F4',out.F4.rows.map(r=>`M${r.M} g${r.gain.toFixed(1)} x${r.ratio.toFixed(1)}`).join(' '));
for(const p of out.F5.pubs){ const at=(sm,C)=>{const s=Math.sqrt(KB*300/C+sm*sm);return 2*(p.M-1)/p.M*Qf(p.snm/s);}; console.log('F5',p.name,'| 1fF thermal',at(0,1e-15).toExponential(1),'| 0.1fF thermal',at(0,1e-16).toExponential(1),'| 1fF +20mV mismatch',at(0.02,1e-15).toExponential(1)); }
console.log('3B2T rate loss',(100*out.code.rateLoss).toFixed(1)+'%');
