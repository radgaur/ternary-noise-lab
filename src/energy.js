// Phase 3: supply energy per decision for random equiprobable data, CMOS-style charging.
// Charging a node from Li up to Lj through a switch from rail Vr draws C*(Lj-Li)*Vr from the supply; discharging draws nothing.
function dynEnergy(M,C,V,dualRail,P){ P=P||new Array(M).fill(1/M); let s=0; const L=k=>k*V/(M-1);
  for(let i=0;i<M;i++) for(let j=i+1;j<M;j++){ const rail=(dualRail&&M===3&&j===1)?V/2:V; s+=P[i]*P[j]*C*(L(j)-L(i))*rail; }
  return s; }
function staticEnergy(M,V,Ist,fclk,P){ return M===3? Ist*V/fclk*(P?P[1]:1/3) : 0; } // ternary gate leaks while holding the middle level

// Protected bus: 64 data wires + 8 check wires (outer levels only) + 1 resend wire. A distance-4 check covers "is this trit zero?".
// A4D, A4 = exact number of 4-wire error patterns this check misses (data wires only; all wires).
const A4D=5064, A4=8405;
function bus(kind,V,si,ss){ // si = independent noise, ss = noise shared by all wires; returns bit error rate, resend rate, payload bits per wire
  const tern=kind[0]==='t', chk=kind.endsWith('+'), m=V/(tern?4:2), c=tern?0.625:0.5, N=ss>0?240:0; let e=0, rs=0, wt=0;
  for(let i=0;i<=N;i++){ const z=N?-12+24*i/N:0, w=N?Math.exp(-z*z/2):1, d=z*ss, Qd=(M,k)=>k*(Qf((M-d)/si)+Qf((M+d)/si)), p=Math.min(1,Qd(m,c)), q=tern?Math.min(1,Qd(V/2,0.5)):p; wt+=w;
    if(!chk){ e+=w*p*(tern?BER3/1.25:1); continue; }
    rs+=w*-Math.expm1((tern?64:72)*Math.log1p(-Math.min(p,1-1e-12))+(tern?8*Math.log1p(-Math.min(q,1-1e-12)):0));
    e+=w*Math.min(0.5,tern?4.4/96*(A4D*p**4+(A4-A4D)*p**3*q):4/64*A4*p**4); }   // 1.1 bit errors per wrong trit
  e/=wt; rs/=wt; const g=1/Math.max(1e-9,1-rs); return {ber:Math.min(0.5,e*(chk?g:1)),resend:rs,g:chk?g:1,bpw:(chk?(tern?96:64)/73:(tern?1.5:1))/(chk?g:1)}; }
function busEnergy(kind,V,C,g,dual,est){ const Et=dynEnergy(3,C,V,dual,[3/8,1/4,3/8])+est, Eb=C*V*V/4; return kind==='b'?Eb:kind==='t'?Et/1.5:kind==='b+'?72*Eb/64*g:(64*Et+8*Eb)/96*g; }
