"""SA73 T80: three figures for A19, from the numbers of Tables 7 to 9 and the saved held-out results."""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'axes.spines.top': False, 'axes.spines.right': False})
S='/tmp/claude-0/-home-claude/0a1f618d-0405-5db3-a0ab-84f1f9545369/scratchpad/'
sc=['Disks','Dwarfs','Early\ntypes','MaNGA','CLASH\ncenters','CLASH\n100 to 600 kpc']
F=[0.153,0.370,0.185,0.116,0.102,0.100]; M=[0.155,0.633,0.182,0.186,0.460,0.526]; H=[0.166,0.440,0.182,0.116,0.102,0.101]
lo=[0.122,0.217,0.106,0.088,0.093,0.070]; hi=[0.176,0.574,0.191,0.143,0.193,0.111]
x=np.arange(6); w=0.26
fig,ax=plt.subplots(figsize=(6.5,3.3))
for i in range(6): ax.fill_between([i-0.45,i+0.45],lo[i],hi[i],color='0.85',lw=0,label='Measurement noise alone, 95 percent range' if i==0 else None)
ax.bar(x-w,F,w,color='#1f4e79',label='One formula (held out)'); ax.bar(x,M,w,color='#c0504d',label="MOND's relation"); ax.bar(x+w,H,w,color='#9bbb59',label='Standard halos (Moster)')
ax.set_xticks(x); ax.set_xticklabels(sc); ax.set_ylabel('Error in acceleration (dex)'); ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig('figs/fig1.pdf'); fig.savefig('figs/fig1.png',dpi=200)
rows=['Stellar\nrule','Switch,\nMoster halo,\nfloor','IMF\ntrend','Sample\nselection','Switch for\nhalo-selected','All-halo\nconcentrations','Threshold on\nred centrals','Hot gas','Cores']
T={'MaNGA':[0.322,0.184,0.114,0.118,0.116,0.116,0.116,0.116,0.116],'CLASH centers':[0.386,0.155,0.155,0.105,0.106,0.106,0.106,0.102,0.102],'CLASH, 100 to 600 kpc':[0.774,0.208,0.209,0.136,0.132,0.132,0.132,0.100,0.100],'Dwarfs':[0.406]+[0.370]*8,'Disks':[0.153]*9}
fig,ax=plt.subplots(figsize=(6.5,3.3))
for (k,v),m,c in zip(T.items(),'osD^v',['#9bbb59','#c0504d','#1f4e79','#8064a2','0.4']): ax.plot(range(9),v,marker=m,ms=4,lw=1.2,color=c,label=k)
ax.axvline(3.5,color='0.6',ls=':',lw=1); ax.text(3.42,0.72,'formula scored blind\non 216 clusters',fontsize=7,color='0.35',va='top',ha='right')
ax.set_xticks(range(9)); ax.set_xticklabels(rows,fontsize=6.5); ax.set_ylabel('Held-out error (dex)'); ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig('figs/fig2.pdf'); fig.savefig('figs/fig2.png',dpi=200)
r=json.load(open(S+'dmfit/res61_MOGF0IESBC_primary.json')); acc={}
for rec in r['records']:
    for pop,d in rec['losses'].items():
        for n,v in d.items(): acc.setdefault(pop,{}).setdefault(n,[]).append(v)
pops=[('disk','Disks'),('dwarfs','Dwarfs'),('ETG','Early\ntypes'),('MaNGA','MaNGA'),('CLASH_centre','CLASH\ncenters'),('CLASH_outer','CLASH\n100 to 600 kpc')]
fig,ax=plt.subplots(figsize=(6.5,3.3)); rng=np.random.default_rng(0); counts=[]
for i,(p,lab) in enumerate(pops):
    v=np.sqrt([np.mean(x) for x in acc[p].values()]); counts.append(len(v))
    ax.scatter(i+rng.uniform(-0.28,0.28,len(v)),v,s=7,color='#1f4e79',alpha=0.55,lw=0)
    ax.plot([i-0.36,i+0.36],[np.median(v)]*2,color='#c0504d',lw=1.6,label='Median' if i==0 else None)
ax.set_yscale('log'); ax.set_xticks(range(6)); ax.set_xticklabels([f'{l}\n({n})' for (p,l),n in zip(pops,counts)]); ax.set_ylabel('Held-out error of each system (dex)'); ax.legend(frameon=False,fontsize=8); fig.tight_layout(); fig.savefig('figs/fig3.pdf'); fig.savefig('figs/fig3.png',dpi=200)
print('systems per population',counts,sum(counts[:5]))
