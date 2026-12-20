#!/usr/bin/env python3
"""Rebuilt plotting code for P3-ID manuscript v4.0. No model, fit or bootstrap.
Run: python plot_figures_1_to_3.py
Exact source CSVs are supplied in data/; input SHA-256 checked before drawing.
"""
from pathlib import Path
import hashlib, json, re, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter
from xml.sax.saxutils import escape

ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser()
p.add_argument('--output-dir',type=Path,default=ROOT/'figures')
args=p.parse_args()
OUT=args.output_dir; OUT.mkdir(parents=True,exist_ok=True)
for rel,sha in json.loads((ROOT/'input_sha256.json').read_text()).items():
    assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==sha, rel

plt.rcParams.update({
    'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,
    'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,
    'axes.edgecolor':'#3b4450','axes.linewidth':0.8,'xtick.labelsize':8.5,
    'ytick.labelsize':8.5,'legend.fontsize':8.4,'legend.frameon':False,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'p3-id-v4','savefig.dpi':320})
BLUE='#0072B2'; ORANGE='#B75106'; GREEN='#00805B'; PURPLE='#7A4C89'
styles={'control':(BLUE,'o'),'joint':(ORANGE,'s')}
def read(name): return pd.read_csv(ROOT/'data'/name)
def grid(ax):
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d6dce1',linewidth=.6)
def save(fig,name,title,desc):
    # No tight bounding box: margins are chosen at final print size.
    fig.savefig(OUT/f'{name}.pdf',metadata={'Title':title,'Subject':desc,
        'Creator':'P3-ID rebuilt plotting script','CreationDate':None,'ModDate':None})
    fig.savefig(OUT/f'{name}.png',dpi=320,metadata={'Title':title,'Description':desc})
    svg=OUT/f'{name}.svg'
    fig.savefig(svg,metadata={'Title':title,'Description':desc,'Date':None})
    content=svg.read_text()
    content=re.sub(r'(<svg\b[^>]*)(>)',r'\1 role="img" aria-labelledby="p3-title p3-desc"\2',content,count=1)
    content=re.sub(r'(<svg\b[^>]*>)',lambda m:m.group(1)+'\n<title id="p3-title">'+escape(title)+'</title>\n<desc id="p3-desc">'+escape(desc)+'</desc>',content,count=1)
    svg.write_text(content)
    plt.close(fig)

# Figure 1: same axes across panels. Positive error change = worsening.
d=read('P3-ID_E7_interpolation_matched_records.csv')
assert len(d)==264 and (d.r2_change>0).all()
fig,axes=plt.subplots(1,2,figsize=(7.5,3.65),sharex=True,sharey=True)
for ax,exp,label,n,worse in zip(axes,['wave_model','controlled'],
   ['(a) Wave-model-based','(b) Controlled synthetic'],[159,105],[0,87]):
    g=d[d.experiment==exp]; assert len(g)==n and (g.abs_error_change_pp>0).sum()==worse
    for arm,(color,marker) in styles.items():
        a=g[g.population==arm]
        ax.scatter(a.r2_change,a.abs_error_change_pp,color=color,marker=marker,s=21,
                   linewidth=.3,edgecolor='white',alpha=.78,label=arm.capitalize())
    ax.axhline(0,color='#20252b',lw=.9,ls='--')
    ax.axvline(0,color='#20252b',lw=.8,ls='--')
    ax.set(xlim=(-.012,.36),ylim=(-80,260),xlabel=r'Change in $R^2$ (C − A)')
    ax.set_title(label,loc='left',pad=9)
    ax.text(.04,.96,f'{worse}/{n} worsened',transform=ax.transAxes,ha='left',va='top',
            fontsize=9,weight='bold',bbox={'facecolor':'white','edgecolor':'none','pad':2})
    grid(ax)
axes[0].set_ylabel('Change in absolute distance error\n(percentage points)')
fig.legend(handles=[Line2D([],[],marker=m,color='none',markerfacecolor=c,markeredgecolor=c,
                           markersize=6,label=a.capitalize()) for a,(c,m) in styles.items()],
           loc='lower center',bbox_to_anchor=(.5,.01),ncol=2)
fig.subplots_adjust(left=.12,right=.985,bottom=.23,top=.88,wspace=.14)
save(fig,'Figure_1','Improved statistical fit and physical distance error',
     'Two scatterplots use the same axes. All 159 wave-model-based windows gain R-squared and reduce absolute distance error. Among 105 controlled synthetic records, 87 worsen and 18 improve. Circles are control, squares joint. Positive vertical values mean worsening. Windows overlap and are not independent.')

# Figure 2: operationally accepted population vs corresponding known reference; common records reported separately.
g=read('P3-ID_E7_geography_occupancy.csv')
g=g[(g.configuration.isin(['A','D']))&(g.comparison=='accepted__reconstructed')].copy()
scales=np.array([.25,1,2.5,5,10]); assert len(g)==20
assert (g[g.scale==.25].count_ratio==1).all() and (g[g.scale==.25].cell_day_jaccard==0).all()
fig,axs=plt.subplots(1,3,figsize=(7.6,3.3))
panels=[('count_ratio','(a) Count ratio','Reconstructed / reference'),
        ('spatial_jaccard','(b) Spatial overlap','Jaccard similarity'),
        ('cell_day_jaccard','(c) Cell-day overlap','Jaccard similarity')]
for ax,(metric,title,ylabel) in zip(axs,panels):
    for cfg,color,ls in [('A',BLUE,'-'),('D',ORANGE,'--')]:
        for arm,marker,fill in [('control','o',color),('joint','s','white')]:
            v=g[(g.configuration==cfg)&(g.arm==arm)].sort_values('scale')
            assert np.array_equal(v.scale.to_numpy(),scales)
            ax.plot(np.arange(5),v[metric],color=color,ls=ls,marker=marker,
                    markerfacecolor=fill,markeredgewidth=1,markersize=5,lw=1.5,
                    label=f'{cfg} · {arm}')
    ax.set_xticks(range(5),['0.25','1','2.5','5','10'])
    ax.set(xlabel='Grid size (°)',ylabel=ylabel)
    ax.set_title(title,loc='left',pad=8)
    grid(ax)
    if metric=='count_ratio':
        ax.axhline(1,color='#60666b',lw=.9,ls=':')
        ax.set_ylim(.96,1.39)
    else: ax.set_ylim(-.015,.58 if metric=='spatial_jaccard' else .32)
h,l=axs[0].get_legend_handles_labels()
fig.legend(h,l,loc='lower center',bbox_to_anchor=(.5,.005),ncol=4,columnspacing=1.4)
fig.subplots_adjust(left=.085,right=.985,bottom=.25,top=.85,wspace=.43)
save(fig,'Figure_2','Source occurrence counts and overlap versus geographical grid size',
     'Three line charts compare A and D for control and joint accepted populations. At 0.25 degrees the count ratios are one while cell-day overlap is zero. At 10 degrees cell-day Jaccard is 0.260 and 0.270 for A, and 0.013 and 0.040 for D. Solid blue curves represent A, dashed orange D, circles control, squares joint.')

# Figure 3: A/D paired ranges and coverage, stored resamples only.
z=read('P3-ID_E7_pacific_paired_summary.csv')
z=z[(z.scope=='AD')&(z.metric.isin(['parallel','mean6','mean12','mean24']))]
blocks=np.array([3,6,12,24]); assert len(z)==16
assert (z.delta_q025<0).all() and (z.delta_q975>0).all()
spec=[('parallel','Instantaneous',BLUE,'o','-'),('mean6','Previous 6 h',ORANGE,'s','--'),
      ('mean12','Previous 12 h',GREEN,'^','-.'),('mean24','Previous 24 h',PURPLE,'D',':')]
fig=plt.figure(figsize=(7.55,5.25))
gs=fig.add_gridspec(2,2,height_ratios=[1.23,1],hspace=.52,wspace=.37)
ax=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);c=fig.add_subplot(gs[1,1])
xx=np.arange(len(blocks))
for i,(met,lab,col,mark,ls) in enumerate(spec):
    y=z[z.metric==met].sort_values('block')
    assert np.array_equal(y.block.to_numpy(),blocks)
    med=y.delta_median.to_numpy()
    offset=(i-1.5)*.13
    ax.errorbar(xx+offset,med,yerr=np.vstack([med-y.delta_q025,y.delta_q975-med]),
                fmt=mark,color=col,markersize=4.5,capsize=2,lw=1.3,label=lab)
    b.plot(xx,100*y.D_gt_A,color=col,marker=mark,ls=ls,markersize=4.5,lw=1.35,label=lab)
ax.axhline(0,color='#20252b',ls='--',lw=.9)
ax.set_ylim(-20,30);ax.set_ylabel('D − A wind (m/s)');ax.set_title('(a) Median and central 95% range',loc='left',pad=6)
b.set_ylim(50,102);b.set_ylabel('D > A among pairs (%)');b.set_title('(b) Positive differences',loc='left',pad=6)
n=z[z.metric=='parallel'].sort_values('block').n.to_numpy()
assert np.array_equal(n,[9716,9054,7390,5809])
c.bar(xx,n/100,width=.57,color='#47758D',edgecolor='#365669',linewidth=.7)
for x,nn in zip(xx,n): c.text(x,nn/100-5,f'{nn:,}',ha='center',va='top',color='white',fontsize=8.3,weight='bold')
c.set_ylim(0,105);c.set_ylabel('Retained pairs (%)');c.set_title('(c) Common-domain coverage',loc='left',pad=6)
for a in [ax,b,c]:
    a.set_xticks(xx,[str(i) for i in blocks]);a.set_xlim(-.48,3.48);grid(a)
    a.set_xlabel('Block length (h)')
h,l=b.get_legend_handles_labels()
fig.legend(h,l,loc='lower center',bbox_to_anchor=(.5,.006),ncol=4,columnspacing=1.1)
fig.subplots_adjust(left=.11,right=.985,bottom=.16,top=.94)
save(fig,'Figure_3','Paired atmospheric sensitivity for observed Pacific swell',
     'Panel a shows positive median D minus A along-path wind differences and central 95 percent resampling ranges which all extend below zero. Panel b shows the fractions of retained pairs with D greater than A. Panel c shows common-domain retained counts of 9716, 9054, 7390 and 5809 out of 10000 per block length, respectively. Retained sets differ. Four wind averaging intervals use distinct marker shapes.')
print('All source hashes and plot-value assertions passed; Figures 1–3 rendered.')
