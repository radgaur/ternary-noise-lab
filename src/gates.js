// Phase 2: gate transfer curves (normalised to VDD = 1), static noise margins, chain Monte Carlo.
function gSig(z){return 0.5*(1+Math.tanh(z));}
function vtcRaw(M,G,u){ if(M===2) return 1-gSig(G*(u-0.5)); return 1-0.5*(gSig(G*(u-0.25))+gSig(G*(u-0.75))); }
function vtc(M,G,u){ const a=vtcRaw(M,G,0), b=vtcRaw(M,G,1); return (vtcRaw(M,G,u)-b)/(a-b); } // exact rails
function slope(M,G,u){const h=1e-6; return (vtc(M,G,u+h)-vtc(M,G,u-h))/(2*h);}
function peakGain(M,G){let m=0; for(let i=0;i<=2000;i++){const s=-slope(M,G,i/2000); if(s>m)m=s;} return m;}
function unityPts(M,G){ const pts=[], n=4000; let prev=-slope(M,G,0)-1;
  for(let i=1;i<=n;i++){ const u=i/n, cur=-slope(M,G,u)-1; if((prev<0)!==(cur<0)){ let lo=(i-1)/n,hi=u; for(let k=0;k<50;k++){const m=(lo+hi)/2,v=-slope(M,G,m)-1; if((v<0)===(prev<0)) lo=m; else hi=m;} pts.push((lo+hi)/2);} prev=cur; }
  return pts; }
function snm(M,G){ const a=unityPts(M,G); if(a.length!==2*(M-1)) return {ok:false,nm:0,list:[]}; const f=u=>vtc(M,G,u), L=[];
  if(M===2){ L.push(a[0]-f(a[1]), f(a[0])-a[1]); }
  else { L.push(a[0]-f(a[3]), f(a[2])-a[1], a[2]-f(a[1]), f(a[0])-a[3]); }
  return {ok:true,nm:Math.min(...L),list:L,pts:a}; }
// one trial: chain of N inverters, start at random level, noise sigma (normalised) at each node, per-gate input offset with sd sOff
function chainTrial(M,G,N,sig,sOff,gauss){ const lv=M===2?[0,1]:[0,0.5,1]; let k=(Math.random()*M)|0, v=lv[k];
  for(let s=0;s<N;s++){ const off=sOff*gauss(); v=vtc(M,G,Math.min(1.2,Math.max(-0.2,v+sig*gauss()+off))); k=M-1-k;
    const dec=M===2?(v>0.5?1:0):(v<0.25?0:v>0.75?2:1); if(dec!==k) return s+1; } return 0; }

