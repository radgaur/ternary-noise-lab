import json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=json.load(open('figdata.json')); B='#1c5fc2'; T='#c2540a'; K='#16201e'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':0.25,'savefig.dpi':200})
# F1
f,a=plt.subplots(figsize=(6,3.4)); r=d['F1']['rows']; lab=['Equal peak swing\nequal bit rate','Equal peak swing\nequal symbol rate','Equal avg power\nequal bit rate','Equal avg power\nequal symbol rate']
v=[x['Vt']/x['Vb'] for x in r]; v2=[x['Vt']/x['Vb'] for x in d['F1']['rows3b2t']]; a.bar([i-0.2 for i in range(4)],v,0.38,color=[T if y<1 else B for y in v],label='ideal log2(3) bits per trit'); a.bar([i+0.2 for i in range(4)],v2,0.38,color=[T if y<1 else B for y in v2],alpha=0.5,hatch='//',label='3 bits in 2 trits'); a.legend(fontsize=8); a.axhline(1,color=K,lw=1); a.set_xticks(range(4)); a.set_xticklabels(lab,fontsize=8)
for i,(y,y2) in enumerate(zip(v,v2)): a.text(i-0.2,y+0.05,f'{y:.2f}',ha='center',fontsize=8); a.text(i+0.2,y2+0.05,f'{y2:.2f}',ha='center',fontsize=8)
a.set_ylabel('Swing needed: ternary ÷ binary'); a.set_title('Fig. 1  Same link, four fairness rules: the winner flips',fontsize=10,loc='left'); f.tight_layout(); f.savefig('fig1_rule_flip.png')
# F2
f,ax=plt.subplots(1,2,figsize=(9,3.6),sharey=True)
for a,(name,c) in zip(ax,d['F2']['cases'].items()):
  for lab,col,ls in [('binary',B,'-'),('ternary (one rail)',T,'-'),('ternary (VDD/2 rail)',T,'--')]:
    p=[q for q in c[lab] if q[1]>1e-30]; a.loglog([q[0] for q in p],[q[1] for q in p],color=col,ls=ls,label=lab)
  a.axvline(70,color='gray',ls=':',lw=1); a.text(75,1e-28,'70 kT',color='gray',fontsize=8); a.set_xlim(1,1e6); a.set_ylim(1e-30,1); a.set_xlabel('Energy per bit (kT)'); a.set_title(name,fontsize=9)
ax[0].set_ylabel('Errors per bit'); ax[1].legend(*ax[0].get_legend_handles_labels(),fontsize=8,loc='lower left'); f.suptitle('Fig. 2  Errors per bit vs supply energy per bit, 1 fF node, 300 K',fontsize=10,x=0.01,ha='left'); f.tight_layout(); f.savefig('fig2_energy.png')
# F3
f,ax=plt.subplots(1,2,figsize=(9,3.4),sharey=True)
for a,M,col in [(ax[0],'2',B),(ax[1],'3',T)]:
  rr=d['F3'][M]['rows']; s=[x['sigma'] for x in rr]
  a.semilogy(s,[x['snmFormula'] for x in rr],'--',color='gray',label='Q(SNM/σ) formula'); a.semilogy(s,[x['gapFormula'] for x in rr],'-',color=col,label='Q(switching gap/σ) formula')
  pts=[(x['sigma'],x['mc']) for x in rr if x['mc']>0]; a.semilogy([p[0] for p in pts],[p[1] for p in pts],'o',color=K,label='Monte Carlo (2×10⁵ trials)')
  a.set_xlabel('Node noise σ / VDD'); a.set_title(('Binary' if M=='2' else 'Ternary')+f" gate, peak gain {d['F3'][M]['peakGain']:.0f}",fontsize=9)
ax[0].set_ylabel('Error per stage'); ax[0].legend(fontsize=8); f.suptitle('Fig. 3  Static noise margin overestimates error; the switching gap predicts it',fontsize=10,x=0.01,ha='left'); f.tight_layout(); f.savefig('fig3_snm_vs_gap.png')
# F4
f,a=plt.subplots(figsize=(6,3.4))
for M,col,lab in [(2,B,'binary'),(3,T,'ternary')]:
  rr=[x for x in d['F4']['rows'] if x['M']==M]; a.semilogx([x['gain'] for x in rr],[x['ratio'] for x in rr],'o-',color=col,label=lab)
a.axhline(1,color=K,lw=1); a.set_xlabel('Peak gain of each gate'); a.set_ylabel('Chain failure: Monte Carlo ÷\nindependent-stage formula'); a.legend(); a.set_title('Fig. 4  Weak gates do not restore the signal (10-gate chain)',fontsize=10,loc='left'); f.tight_layout(); f.savefig('fig4_gain.png')
# F5
f,a=plt.subplots(figsize=(10,3.8)); cols=[T,'#e08a3c',B,'#8a5a2b']
for p,col in zip(d['F5']['pubs'],cols):
  for sm,ls in [('0','-'),('0.02','--')]:
    c=[q for q in p['curves'][sm] if q[1]>1e-30]; 
    if c: a.loglog([q[0]*1e15 for q in c],[q[1] for q in c],color=col,ls=ls,label=p['name'] if sm=='0' else None)
a.set_ylim(1e-30,1); a.set_xlabel('Node capacitance (fF)'); a.set_ylabel('Error per decision (from SNM, pessimistic)'); a.legend(fontsize=7,loc='upper left',bbox_to_anchor=(1.01,1)); a.set_title('Fig. 5  Published noise margins as error rates, 300 K (solid: thermal; dashed: + 20 mV mismatch)',fontsize=9,loc='left'); f.tight_layout(); f.savefig('fig5_published.png')
print('ok')
