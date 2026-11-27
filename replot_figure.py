import csv, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open('data/tpc.csv')))
fig,axes=plt.subplots(1,2,figsize=(7.2,2.75),layout='constrained')
colors=['#1f77b4','#d95f02','#2a8d63'];styles={.75:'--',1.:'-'}
for ai,a in enumerate([.5,.75,1.]):
 for z in [.75,1.]:
  r=[x for x in rows if float(x['a_factor'])==a and float(x['z_factor'])==z]
  t=np.array([float(x['T']) for x in r]);op=np.array([float(x['lambda_operator']) for x in r]);ref=np.array([float(x['lambda_reference']) for x in r]);err=abs(op/ref-1)
  label=fr'$a_0\times{a:g},\ z_0\times{z:g}$'
  axes[0].plot(t,op,color=colors[ai],ls=styles[z],lw=1.25,label=label)
  axes[0].plot(t[::10],ref[::10],'o',color=colors[ai],ms=3,mfc='white',mew=.65)
  axes[1].semilogy(t,np.maximum(err,1e-16),color=colors[ai],ls=styles[z],lw=.9)
axes[0].axhline(1,color='gray',lw=.7,ls=':');axes[0].set(xlabel='Constant temperature (°C)',ylabel='Annual multiplier $\Lambda$',title='(a) Continuation and direct reference',xlim=(0,30))
axes[1].set(xlabel='Constant temperature (°C)',ylabel='Relative multiplier discrepancy',title='(b) Agreement on the comparison grid',xlim=(0,30),ylim=(1e-14,1e-7))
axes[0].legend(fontsize=6.8,ncol=2,loc='upper left',frameon=False)
for ax in axes:
 ax.tick_params(labelsize=8);ax.xaxis.label.set_size(9);ax.yaxis.label.set_size(9);ax.title.set_size(9);ax.spines[['top','right']].set_visible(False)
fig.savefig('figures/tpc_validation.pdf');fig.savefig('figures/tpc_validation.png',dpi=180)
