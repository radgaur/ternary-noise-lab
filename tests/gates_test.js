const fs=require('fs');const G=new Function(fs.readFileSync(require('path').join(__dirname,'..','src','gates.js'),'utf8')+';return {vtc,snm,peakGain,chainTrial,unityPts};')();
function Q(x){const t=1/(1+0.5*Math.abs(x/Math.SQRT2)),z=Math.abs(x/Math.SQRT2);const r=t*Math.exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));return 0.5*(x>=0?r:2-r);}
function g(){let u=0;while(!u)u=Math.random();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*Math.random());}
const pr=(n,ok,d)=>{console.log(ok?'PASS':'FAIL',n,d||'');if(!ok)process.exitCode=1;};
pr('rails exact',Math.abs(G.vtc(2,20,0)-1)<1e-12&&Math.abs(G.vtc(3,20,1))<1e-12);
pr('ternary middle = 0.5',Math.abs(G.vtc(3,20,0.5)-0.5)<1e-9);
const b=G.snm(2,400),t=G.snm(3,400); pr('high-gain limit binary SNM -> 0.5',Math.abs(b.nm-0.5)<0.01,b.nm.toFixed(4)); pr('high-gain limit ternary SNM -> 0.25',Math.abs(t.nm-0.25)<0.01,t.nm.toFixed(4));
for(const Gn of [8,20,40]) console.log('G',Gn,'gain b',G.peakGain(2,Gn).toFixed(1),'t',G.peakGain(3,Gn).toFixed(1),'SNM b',G.snm(2,Gn).nm.toFixed(3),'t',G.snm(3,Gn).nm.toFixed(3));
pr('low gain ternary has no valid margin (gain<1 region)',!G.snm(3,3).ok);
// MC vs per-stage formula at moderate noise: first-stage failure probability approximated by factor*Q(NM/sigma)
for(const [M,Gn,s] of [[2,20,0.12],[3,40,0.07]]){ const N=1,T=200000; let f=0; for(let i=0;i<T;i++) if(G.chainTrial(M,Gn,N,s,0,g)) f++;
  const nm=G.snm(M,Gn).nm, fac=2*(M-1)/M; console.log('M',M,'MC stage err',(f/T).toExponential(2),'formula fac*Q(SNM/s)',(fac*Q(nm/s)).toExponential(2),'ideal-threshold fac*Q(halfgap/s)',(fac*Q((M===2?0.5:0.25)/s)).toExponential(2)); }
console.log('--- chains N=10');
for(const [M,Gn,s] of [[2,20,0.12],[2,4,0.12],[3,40,0.07],[3,10,0.07]]){ const N=10,T=60000; let f=0; for(let i=0;i<T;i++) if(G.chainTrial(M,Gn,N,s,0,g)) f++;
  const fac=2*(M-1)/M, p=fac*Q((M===2?0.5:0.25)/s), ind=1-Math.pow(1-p,N); console.log('M',M,'G',Gn,'gain',G.peakGain(M,Gn).toFixed(1),'MC chain fail',(f/T).toExponential(2),'independent-stage prediction',ind.toExponential(2),'ratio',((f/T)/ind).toFixed(2)); }
