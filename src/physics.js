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
// code '3b2t': 3 bits on 2 trits, pair (0,0) unused. Outer levels are then used 3/8 of the time each and the middle 1/4.
const MAP=[[0,0],[0,1],[1,0],[0,2],[2,1],[2,2],[2,0],[1,2]];   // MAP[bits] = trit pair (0,1,2 = low, middle, high); neighbours differ by one bit
const UNMAP=(()=>{const u=new Array(9).fill(0); MAP.forEach(([a,b],k)=>u[3*a+b]=k); return u;})();   // unused pair (1,1) is read as 000
const POP=k=>{let c=0; while(k){c+=k&1;k>>=1;} return c;}, GRAY4=[0,1,3,2];
// bit errors per bit, in units of Q(x), counted over every one-level error of the table
const BER3=(()=>{let c=0; MAP.forEach(([a,b],k)=>{for(const [p,q] of [[a+1,b],[a-1,b],[a,b+1],[a,b-1]]) if(p>=0&&p<3&&q>=0&&q<3) c+=POP(k^UNMAP[3*p+q]);}); return c/24;})();
function geom(M,power,code){
  const pk=M===3&&code==='3b2t', v=pk?0.75:(M*M-1)/12;                       // v = mean square level, in level spacings
  const delta = power==='avg' ? Math.sqrt(0.25/v) : 1/(M-1);
  const serF=pk?1.25:2*(M-1)/M, factor=pk?BER3:(M===4?0.75:serF);            // factor: bit errors per bit (ideal ternary has no bit table: symbol errors)
  const P=pk?[3/8,1/4,3/8]:new Array(M).fill(1/M);
  return {M,delta,alpha:(M-1)*delta,v,P,serF,factor,isBER:M!==3||pk,bits:pk?1.5:Math.log2(M)};
}
// Folded power gain of the wire (rectangular pulse, loss at every frequency), sampled over half the symbol rate.
const _fc=new Map(), NF=160;
function fold(Rs,la,lb){ const key=Rs+'|'+la+'|'+lb, c=_fc.get(key); if(c) return c; const F=new Float64Array(NF);
  for(let i=0;i<NF;i++){ const v=(i+0.5)/NF*0.5; let a=0; for(let k=-8;k<=8;k++){ const w=Math.abs(v+k), f=w*Rs/1e9, z=Math.PI*w, q=z<1e-9?1:Math.sin(z)/z; a+=q*q*Math.pow(10,-(la*Math.sqrt(f)+lb*f)/10); } F[i]=a; }
  if(_fc.size>600) _fc.clear(); _fc.set(key,F); return F; }
// Signal-to-noise ratio after the receiver, from the ratio s0 it would have on a lossless wire.
function snrOut(s0,F,ch){ let a=0; if(ch==='dfe'){ for(const g of F) a+=Math.log1p(s0*g); return Math.expm1(a/NF); } for(const g of F) a+=1/(1+s0*g); return NF/a-1; }
const _sc=new Map();
function s0For(snr,Rs,p){ if(!p.ch||p.ch==='one') return snr/Math.pow(lossGain(Rs,p),2); const key=[snr,Rs,p.la,p.lb,p.ch].join('|'), c=_sc.get(key); if(c!==undefined) return c;
  const F=fold(Rs,p.la,p.lb); let lo=0,hi=60; for(let i=0;i<48;i++){const m=(lo+hi)/2; if(snrOut(Math.exp(m),F,p.ch)<snr) lo=m; else hi=m;} const r=Math.exp((lo+hi)/2); if(_sc.size>2000) _sc.clear(); _sc.set(key,r); return r; }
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
// Information per trit for 3 bits on 2 trits (8 equally likely pairs, hard decisions).
function infoPair(x){ if(!(x>1e-9)) return 0; const s=1/(2*x), W=[0,1,2].map(i=>[0,1,2].map(j=>Math.max(0,QQ(j===0?-Infinity:(j-0.5-i)/s)-QQ(j===2?Infinity:(j+0.5-i)/s))));
  const py=new Array(9).fill(0); let hyx=0; for(const [a,b] of MAP) for(let c=0;c<3;c++) for(let d=0;d<3;d++){const q=W[a][c]*W[b][d]; py[3*c+d]+=q/8; hyx+=hx(q)/8;}
  return Math.max(0,py.reduce((h,q)=>h+hx(q),0)-hyx)/2; }
// Swing needed for the target error rate. s0 is the lossless-wire SNR the receiver must be given.
function reqFrom(p,g0,B,xs,s0){ const n=noiseParts(B,p,0), n0=n.th*n.th+n.shot*n.shot+n.amp*n.amp, disc=g0.delta*g0.delta*g0.v-s0*p.ki*p.ki*g0.alpha*g0.alpha;
  return {xs,Vreq:disc>0?Math.sqrt(s0*n0/disc):Infinity,kmax:g0.delta*Math.sqrt(g0.v/s0)/g0.alpha}; }
function reqSwing(p,g0,B,gain){ const xs=Qinv(Math.pow(10,-p.tgt)/g0.factor); return reqFrom(p,g0,B,xs,4*g0.v*xs*xs/(gain*gain)); }
function evalSys(p,M,power,Rs,refB,withInfo=true){
  const g0=geom(M,power,p.code), B=p.bwFixed?refB:Rs/2, vpp=g0.alpha*p.V, n=noiseParts(B,p,vpp);
  let gain=lossGain(Rs,p); if(p.ch&&p.ch!=='one'){ const s0=Math.pow(g0.delta*p.V/n.tot,2)*g0.v; gain=Math.sqrt(snrOut(s0,fold(Rs,p.la,p.lb),p.ch)/s0); }   // effective gain after equalising
  const d=g0.delta*p.V*gain, x=d/(2*n.tot), ser=g0.serF*Qf(x), ber=g0.factor*Qf(x);
  const xs=Qinv(Math.pow(10,-p.tgt)/g0.factor), rq=reqFrom(p,g0,B,xs,s0For(4*g0.v*xs*xs,Rs,p)), pk=M===3&&p.code==='3b2t', info=withInfo?(pk?infoPair(x):infoRate(M,x)):NaN;
  return {M,g0,Rs,B,gain,vpp,n,d,x,ser,ber,xs:rq.xs,Vreq:rq.Vreq,kmax:rq.kmax,eps:ser*Rs,info,thr:withInfo?Rs*info:NaN,
    avgPower:Math.pow(g0.delta*p.V,2)*g0.v};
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
      wReq:win(e.b.Vreq,e.t.Vreq,true), wSer:win(e.b.ber,e.t.ber,true), wThr:win(e.b.thr,e.t.thr,false)}; });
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
