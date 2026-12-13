const KB = 1.380649e-23, QE = 1.602176634e-19;
const hx = x => x > 0 ? -x * Math.log2(x) : 0;
function erfc(x){const z=Math.abs(x),t=1/(1+0.5*z);
  const r=t*Math.exp(-z*z-1.26551223+t*(1.00002368+t*(0.37409196+t*(0.09678418+t*(-0.18628806+t*(0.27886807+t*(-1.13520398+t*(1.48851587+t*(-0.82215223+t*0.17087277)))))))));
  return x>=0?r:2-r;}
function Qf(x){return 0.5*erfc(x/Math.SQRT2);}
function QQ(z){return z===-Infinity?1:(z===Infinity?0:Qf(z));}
const _qi=new Map();
function Qinv(p){ if(p>=0.5) return 0; const c=_qi.get(p); if(c!==undefined) return c; let lo=0,hi=40; for(let i=0;i<56;i++){const m=(lo+hi)/2; if(Qf(m)>p) lo=m; else hi=m;} const r=(lo+hi)/2; if(_qi.size>200) _qi.clear(); _qi.set(p,r); return r; }
// Geometry of an M-level PAM signal. V = binary peak-to-peak swing.
// delta = level spacing / V, alpha = peak-to-peak / V, factor = 2(M-1)/M.
function geom(M,power){
  const delta = power==='avg' ? Math.sqrt(3/(M*M-1)) : 1/(M-1);
  return {M, delta, alpha:(M-1)*delta, factor:2*(M-1)/M, bits:Math.log2(M)};
}
function lossGain(Rs,p){ const fN=Rs/2e9; return Math.pow(10,-(p.la*Math.sqrt(fN)+p.lb*fN)/20); }
function noiseParts(B,p,vppTx){
  const th=Math.sqrt(4*KB*p.T*p.R*B), shot=p.R*Math.sqrt(2*QE*p.I*B), amp=p.en*1e-9*Math.sqrt(B), int=p.ki*vppTx;
  return {th,shot,amp,int,tot:Math.sqrt(th*th+shot*shot+amp*amp+int*int)};
}
// Exact mutual information (bits per symbol) of the hard-decision M-PAM channel, uniform input.
function infoRate(M,x){
  if(!(x>1e-9)) return 0;
  const s=1/(2*x), pos=k=>k-(M-1)/2, P=[], py=new Array(M).fill(0); let hyx=0;
  for(let i=0;i<M;i++){ const row=[];
    for(let j=0;j<M;j++){ const lo=j===0?-Infinity:(pos(j)-0.5), hi=j===M-1?Infinity:(pos(j)+0.5);
      const zlo = lo===-Infinity?-Infinity:(lo-pos(i))/s, zhi = hi===Infinity?Infinity:(hi-pos(i))/s;
      const pr=Math.max(0,QQ(zlo)-QQ(zhi)); row.push(pr); py[j]+=pr/M; hyx+=hx(pr)/M; }
    P.push(row); }
  let hy=0; for(const q of py) hy+=hx(q);
  return Math.max(0,hy-hyx);
}
// Swing needed for the target error rate, given receive gain g.
function reqSwing(p,g0,B,gain){
  const n=noiseParts(B,p,0), s0=Math.sqrt(n.th*n.th+n.shot*n.shot+n.amp*n.amp);
  const xs=Qinv(Math.pow(10,-p.tgt)/g0.factor), a=g0.delta*gain;
  const disc=a*a-4*xs*xs*p.ki*p.ki*g0.alpha*g0.alpha;
  return {xs, Vreq: disc>0 ? 2*xs*s0/Math.sqrt(disc) : Infinity, kmax: a/(2*xs*g0.alpha)};
}
function evalSys(p,M,power,Rs,refB,withInfo=true){
  const g0=geom(M,power), B=p.bwFixed?refB:Rs/2, gain=lossGain(Rs,p);
  const vpp=g0.alpha*p.V, n=noiseParts(B,p,vpp), d=g0.delta*p.V*gain, x=d/(2*n.tot), ser=g0.factor*Qf(x);
  const rq=reqSwing(p,g0,B,gain), info=withInfo?infoRate(M,x):NaN;
  return {M,g0,Rs,B,gain,vpp,n,d,x,ser,xs:rq.xs,Vreq:rq.Vreq,kmax:rq.kmax,eps:ser*Rs,info,thr:withInfo?Rs*info:NaN,
    avgPower:Math.pow(g0.delta*p.V,2)*(M*M-1)/12};
}
function evaluate(p,withInfo=true){
  const Mt=p.Mt||3, bitsT=(Mt===3&&p.code==='3b2t')?1.5:Math.log2(Mt), RsB=p.Rb, RsT=p.rate==='bit'?p.Rb/bitsT:p.Rb, refB=p.Rb/2;
  return {b:evalSys(p,2,p.power,RsB,refB,withInfo), t:evalSys(p,Mt,p.power,RsT,refB,withInfo)};
}
function win(a,b,lowerBetter){
  const bad=v=>!isFinite(v)||Number.isNaN(v);
  if(bad(a)&&bad(b)) return 'tie'; if(bad(a)) return lowerBetter?'t':'b'; if(bad(b)) return lowerBetter?'b':'t';
  if(Math.abs(a-b)<=1e-9*Math.max(Math.abs(a),Math.abs(b))||(Math.abs(a)<1e-300&&Math.abs(b)<1e-300)) return 'tie';
  return (a<b)===lowerBetter?'b':'t';
}
const CONVS=[['peak','bit'],['peak','sym'],['avg','bit'],['avg','sym']];
function matrix(p){
  return CONVS.map(([power,rate])=>{ const e=evaluate({...p,power,rate});
    return {power,rate,e,
      wReq:win(e.b.Vreq,e.t.Vreq,true), wSer:win(e.b.ser,e.t.ser,true), wThr:win(e.b.thr,e.t.thr,false)}; });
}
// Log-ratio of required swings (t over b) for the current convention, used by the verdict map.
function swingRatio(p){
  const e=evaluate(p,false), a=e.b.Vreq, b=e.t.Vreq;
  if(!isFinite(a)&&!isFinite(b)) return NaN; if(!isFinite(a)) return -Infinity; if(!isFinite(b)) return Infinity;
  return Math.log(b/a);
}
// Margin translator: quoted noise margin and noise sigma to stage error probability and chain failure.
function stageError(NM,sigma){return Qf(NM/sigma);}
function chainFail(p,N){return p<=0?0:-Math.expm1(N*Math.log1p(-p));}
// Elasticity of the decision margin x with respect to each parameter (1 percent change gives eps percent).
function elasticities(p,key){
  const names=['T','R','Rb','en','I','ki','V','la','lb'], out={}, base=evaluate(p,false)[key].x;
  for(const k of names){ const v=p[k]; if(!(v>0)){out[k]=0;continue;}
    const hi=evaluate({...p,[k]:v*1.001},false)[key].x, lo=evaluate({...p,[k]:v/1.001},false)[key].x;
    out[k]=(Math.log(hi)-Math.log(lo))/(2*Math.log(1.001)); }
  return out;
}
