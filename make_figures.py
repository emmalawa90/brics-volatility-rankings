# make_figures.py -- Figures 1 and 2. Run from this folder: python make_figures.py
# Needs brics_panel_clean.csv (see README) and R_output/faba_revision/D_regime_summary.csv
import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'serif','font.serif':['Liberation Serif','DejaVu Serif'],'font.size':9,
  'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#555','axes.linewidth':0.6,
  'xtick.color':'#333','ytick.color':'#333','xtick.major.width':0.6,'ytick.major.width':0.6})
import os
os.makedirs('R_output/figures',exist_ok=True)
P=pd.read_csv('brics_panel_clean.csv',parse_dates=['date'])
WIN={'BR':("2011-06-29","2025-09-23"),'RU':("2011-11-10","2024-06-19"),'IN':("2011-06-23","2025-09-23"),'CN':("2011-06-10","2022-02-10"),'SA':("2011-04-26","2025-09-22")}
NT={'BR':706,'RU':632,'IN':706,'CN':519,'SA':720}
LAB={'BR':'Brazil','RU':'Russia','IN':'India','CN':'China','SA':'South Africa'}
fig,axs=plt.subplots(5,1,figsize=(6.3,7.6),sharex=True)
check={}
for ax,mk in zip(axs,WIN):
    d=P[(P.date>=WIN[mk][0])&(P.date<=WIN[mk][1])&P[mk+'_index'].notna()][['date',mk+'_index']]
    r=100*np.diff(np.log(d[mk+'_index'].values)); dt=d.date.values[1:]
    check[mk]=(len(r),NT[mk])
    ts=dt[len(r)-NT[mk]]
    ax.axvspan(ts,dt[-1],color='#e3e3e3',lw=0)
    ax.plot(dt,r,color='#222',lw=0.35)
    ax.set_ylim(-max(abs(np.percentile(r,[0.05,99.95])))*1.15, max(abs(np.percentile(r,[0.05,99.95])))*1.15)
    ax.text(0.005,0.97,LAB[mk],transform=ax.transAxes,va='top',ha='left',fontsize=9,fontweight='bold')
    ax.set_ylabel('Return (%)',fontsize=8); ax.tick_params(labelsize=8)
    ax.grid(axis='y',color='#ddd',lw=0.4); ax.set_axisbelow(True)
    clip=np.abs(r)>ax.get_ylim()[1]
    if clip.any():
        for t,v in zip(dt[clip],r[clip]):
            y=ax.get_ylim()[1 if v>0 else 0]*0.97
            ax.annotate(f'{v:.0f}'.replace('-','−'),(t,y),fontsize=6.5,ha='left',va='top' if v>0 else 'bottom',xytext=(2,0),textcoords='offset points')
axs[0].text(0.995,0.97,'Test sample',transform=axs[0].transAxes,ha='right',va='top',fontsize=8,color='#444')
fig.tight_layout(h_pad=0.6); fig.savefig('R_output/figures/figure1_returns.png',dpi=300)
# Figure 2
D=pd.read_csv('R_output/faba_revision/D_regime_summary.csv')
kinds=[('outcome','Outcome-conditioned (top decile of squared return)','o','#111','#111'),
       ('EWMA','Ex ante: EWMA forecast above its expanding median','s','#111','white'),
       ('realised','Ex ante: 20-day realized variance above its trailing 90th percentile','^','#111','white')]
mk=['Brazil','Russia','India','China','South Africa']
fig,ax=plt.subplots(figsize=(6.3,3.6))
for k,(key,lab,m,ec,fc) in enumerate(kinds):
    s=D[D.Regime.str.contains(key)].set_index('Market').loc[mk]
    y=np.arange(len(mk))[::-1]+(k-1)*0.22
    ax.errorbar(s.Spearman,y,xerr=[s.Spearman-s.Boot_CI_low,s.Boot_CI_high-s.Spearman],fmt=m,mec=ec,mfc=fc,ecolor='#777',
                elinewidth=0.8,capsize=0,ms=5.5,mew=1,label=lab,lw=0)
ax.axvline(0,color='#555',lw=0.7,ls='--')
ax.set_yticks(np.arange(len(mk))[::-1]); ax.set_yticklabels(mk)
ax.set_xlim(-1.05,1.05); ax.set_xlabel('Spearman correlation between calm-period and turbulent-period QLIKE rankings')
ax.grid(axis='x',color='#e2e2e2',lw=0.4); ax.set_axisbelow(True)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.2),frameon=False,fontsize=8,ncol=1,handletextpad=0.4)
fig.tight_layout(); fig.savefig('R_output/figures/figure2_regimes.png',dpi=300)
