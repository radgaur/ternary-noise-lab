// Phase 3: supply energy per decision for random equiprobable data, CMOS-style charging.
// Charging a node from Li up to Lj through a switch from rail Vr draws C*(Lj-Li)*Vr from the supply; discharging draws nothing.
function dynEnergy(M,C,V,dualRail){ let s=0; const L=k=>k*V/(M-1);
  for(let i=0;i<M;i++) for(let j=0;j<M;j++){ if(L(j)<=L(i)) continue; const rail=(dualRail&&M===3&&j===1)?V/2:V; s+=C*(L(j)-L(i))*rail; }
  return s/(M*M); }
function staticEnergy(M,V,Ist,fclk){ return M===3? Ist*V/fclk/3 : 0; } // ternary gate leaks while holding the middle level (1/3 of the time)
