#!/usr/bin/env python3
"""Render Figure 1 B-D with conditional partial-RDA tests in panel D.
Usage: python 18_render_figure1_Kaiju.py TABLES14 TESTS18 OUTDIR
"""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
from matplotlib.ticker import MaxNLocator,FuncFormatter
from scipy.stats import f as f_dist,probplot
from PIL import Image

tables,test_root,out=map(Path,sys.argv[1:4]);out.mkdir(parents=True,exist_ok=False)
sig=pd.read_csv(test_root/'18_unique_fraction_tests.csv')
assert len(sig)==9 and not sig.duplicated(['depth_cm','component']).any()
assert json.loads((test_root/'18_independent_validation.json').read_text())['all_passed']
assert np.isfinite(sig.q_BH_9).all()
read=lambda n:pd.read_csv(tables/(n+'.csv'))
STAGES=['Degraded','Early restoration','Intermediate restoration','Advanced restoration','Conserved']
COLORS=dict(zip(STAGES,['#C54C43','#D59127','#8870B3','#26867B','#3273A5']))
SHORT=['Degr.','Early','Inter.','Adv.','Cons.'];LOCS={'Carmen':'o','Cozumel':'s','Tuxpan':'^'}
DEPTH_SIZES={5:19,20:34,40:55}
COMPONENTS={'restoration4':('Restoration stage','#43886D'),'ECI_PC1':('Environment','#C47A32'),'locality':('Locality','#246D8C')}
hp=read('kaiju_hill_profiles');em=read('kaiju_hill_emm');ht=read('kaiju_hill_tests').query("role=='primary'")
scores=read('kaiju_full_pcoa');test=read('kaiju_full_composition').query("term=='restoration4'").iloc[0]
vp=read('kaiju_full_varpart');summary=read('run_summary').iloc[0]
assert summary.n_candidates==0, 'This layout explicitly records a zero-candidate result; revise layout for a nonempty set.'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':9,'axes.titlesize':9,
 'xtick.labelsize':7.5,'ytick.labelsize':8,'axes.spines.top':False,'axes.spines.right':False,
 'axes.linewidth':.6,'svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(7.3,8.35))
def panel(letter,y,title):
 fig.text(.025,y,letter,weight='bold',size=12);fig.text(.064,y,title,weight='bold',size=10)
panel('b',.967,'Diversity within sediment profiles')
metrics=[('q0_richness','Richness'),('q1_exp_shannon','Exponential Shannon'),('q2_inverse_simpson','Inverse Simpson')]
for k,(metric,title) in enumerate(metrics):
 ax=fig.add_axes([.100+k*.304,.765,.237,.147]);ax.set_title(title,pad=17,size=8.5,weight='bold')
 q=ht.set_index('response').loc[metric,'q_BH'];ax.text(.5,1.025,f'Stage BH q = {q:.3f}',transform=ax.transAxes,ha='center',fontsize=7.5,color='#4D545B')
 for j,stage in enumerate(STAGES):
  rows=hp[hp.restoration4==stage].sort_values('profile_id');offs=np.linspace(-.16,.16,len(rows))
  ax.scatter(j+offs,rows[metric],s=19,c=COLORS[stage],edgecolors='#3B4248',linewidths=.45,zorder=3)
  r=em[(em.response==metric)&(em.restoration4==stage)].iloc[0]
  ax.errorbar(j,r.estimate,yerr=[[r.estimate-r.conf_low],[r.conf_high-r.estimate]],fmt='D',markersize=4.5,
    mfc=COLORS[stage],mec='#20272C',mew=.6,ecolor='#20272C',elinewidth=1,capsize=2,zorder=5)
 ax.set_xticks(range(5),[f'{s}\n(n={n})' for s,n in zip(SHORT,[3,3,5,3,3])]);ax.tick_params(axis='x',length=0)
 ax.set_xlim(-.5,4.5);ax.grid(axis='y',color='#E5E8EA',lw=.5,zorder=0);ax.margins(y=.17)
 ax.yaxis.set_major_locator(MaxNLocator(4));ax.yaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:,.0f}'))
 if k==0:ax.set_ylabel('Profile-mean diversity',labelpad=4)
fig.text(.095,.706,'Circles: profiles   Diamonds and bars: locality-adjusted means and 95% CIs',size=8,color='#4D545B')
panel('c',.665,'Taxonomic composition')
fig.text(.100,.639,f'Kaiju · {int(summary.n_taxa):,} species-level taxids · Bacteria and Archaea',size=8,color='#4D545B')
ax=fig.add_axes([.100,.323,.590,.294])
for stage in STAGES:
 sub=scores[scores.restoration4==stage];xy=sub[['PCoA1','PCoA2']].to_numpy();vals,vecs=np.linalg.eigh(np.cov(xy,rowvar=False))
 ii=vals.argsort()[::-1];vals,vecs=vals[ii],vecs[:,ii];radius=np.sqrt(2*f_dist.ppf(.68,2,len(xy)-1))
 angle=np.degrees(np.arctan2(vecs[1,0],vecs[0,0]));wh=2*radius*np.sqrt(np.maximum(vals,0))
 ax.add_patch(Ellipse(xy.mean(0),*wh,angle=angle,facecolor=COLORS[stage],edgecolor='none',alpha=.08,zorder=1))
 ax.add_patch(Ellipse(xy.mean(0),*wh,angle=angle,facecolor='none',edgecolor=COLORS[stage],alpha=.65,lw=.7,zorder=2))
 for loc,marker in LOCS.items():
  s=sub[sub.locality==loc]
  ax.scatter(s.PCoA1,s.PCoA2,s=s.depth_cm.map(DEPTH_SIZES),marker=marker,c=COLORS[stage],edgecolors='#303B43',lw=.5,zorder=4)
ax.axhline(0,c='#C6CCD0',lw=.6,zorder=0);ax.axvline(0,c='#C6CCD0',lw=.6,zorder=0);ax.grid(color='#E9ECEE',lw=.45)
ax.set_aspect('equal',adjustable='datalim');ax.margins(.13);ax.xaxis.set_major_locator(MaxNLocator(5));ax.yaxis.set_major_locator(MaxNLocator(5))
ax.set_xlabel(f'PCoA1 ({100*scores.PCoA1_variance.iloc[0]:.1f}%)');ax.set_ylabel(f'PCoA2 ({100*scores.PCoA2_variance.iloc[0]:.1f}%)')
handles=[Line2D([],[],marker='o',color='none',mfc=COLORS[s],mec='#303B43',mew=.5,ms=5,label=s.replace(' restoration','')) for s in STAGES]
fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.717,.631),frameon=False,fontsize=8,title='Restoration stage',title_fontsize=8,borderpad=0,labelspacing=.65)
handles=[Line2D([],[],marker=v,color='none',mfc='#DBE0E3',mec='#303B43',ms=5,label=k) for k,v in LOCS.items()]
fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.717,.469),frameon=False,fontsize=8,title='Locality',title_fontsize=8,borderpad=0,labelspacing=.6)
handles=[Line2D([],[],marker='o',color='none',mfc='#DBE0E3',mec='#303B43',mew=.5,ms=np.sqrt(v),label=f'{k} cm') for k,v in DEPTH_SIZES.items()]
fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.717,.355),frameon=False,fontsize=8,title='Depth',title_fontsize=8,borderpad=0,labelspacing=.5)
fig.text(.100,.258,f'Stage: R² = {test.R2:.3f}; pseudo-F = {test.F:.2f}; P = {test.p_value:.3f}',size=8)
fig.text(.100,.235,'Ellipses: 68% sample distributions. No taxa passed the bimodal-candidate criteria.',size=7.7,color='#4D545B')
panel('d',.195,'Relative shares of unique variation')
ax=fig.add_axes([.100,.065,.830,.100]);left=np.zeros(3)
for key,(label,color) in COMPONENTS.items():
 v=vp[vp.component==key].set_index('depth_cm').loc[[5,20,40],'relative_share_percent'].to_numpy()
 ax.barh(range(3),v,left=left,height=.63,color=color,edgecolor='white',lw=.7,zorder=3)
 for i,n in enumerate(v):
  q=float(sig[(sig.depth_cm==[5,20,40][i])&(sig.component==key)].q_BH_9.iloc[0])
  mark='***' if q<.001 else '**' if q<.01 else '*' if q<.05 else ''
  label=f'{n:.1f}%'+(' '+mark if mark else '')
  if n>=5:ax.text(left[i]+n/2,i,label,ha='center',va='center',size=7.7,color='white',weight='bold')
  elif n>0:ax.annotate(label,(left[i]+n/2,i),xytext=(0,8),textcoords='offset points',ha='center',va='bottom',fontsize=7.1,color='#20272C',weight='bold',arrowprops=dict(arrowstyle='-',lw=.5,color='#4D545B'),bbox=dict(facecolor='white',edgecolor='none',pad=.2))
 left+=v
assert np.allclose(left,100)
ax.set_yticks(range(3),['5 cm','20 cm','40 cm']);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xticks([0,25,50,75,100]);ax.tick_params(axis='y',length=0)
ax.set_xlabel('Relative share of unique adjusted variation (%)',labelpad=3);ax.spines['left'].set_visible(False);ax.grid(axis='x',color='#E5E8EA',lw=.5,zorder=0)
handles=[Line2D([],[],lw=5,color=c,label=l) for l,c in COMPONENTS.values()]
fig.legend(handles=handles,loc='center',bbox_to_anchor=(.54,.177),ncol=3,frameon=False,fontsize=7.5,columnspacing=1.5)
fig.text(.100,.006,'** BH q < 0.01; all other unique fractions: q ≥ 0.05 (nine partial-RDA tests).',size=7.1,color='#303840')
# Source data for all fractions, including the zero-width environmental segment.
joined=vp.merge(sig[['depth_cm','component','pseudo_F','p_value','q_BH_9','significance','permutation_block','n_permutations']],on=['depth_cm','component'],validate='one_to_one')
assert np.allclose(joined.unique_adjusted_R2,sig.set_index(['depth_cm','component']).loc[list(zip(joined.depth_cm,joined.component))].unique_adjusted_R2)
joined.to_csv(out/'18_panelD_source_data.csv',index=False)
for ext in ['png','pdf','svg']:fig.savefig(out/f'18_Figure1_Kaiju_B-D.{ext}',dpi=600,facecolor='white')
with Image.open(out/'18_Figure1_Kaiju_B-D.png') as im:
 im.verify()
with Image.open(out/'18_Figure1_Kaiju_B-D.png') as im:
 im.thumbnail((1100,1400));im.save(out/'18_Figure1_Kaiju_preview.png')
plt.close(fig)

# Diagnostics make influence visible without deleting biological samples.
diag=read('kaiju_hill_diagnostics');fig,axes=plt.subplots(3,2,figsize=(7.3,8.1))
for i,(metric,title) in enumerate(metrics):
 d=diag[diag.response==metric];a=axes[i,0]
 a.scatter(d.fitted,d.standardized_residual,color='#246D8C',s=20);a.axhline(0,color='gray',lw=.6)
 a.set(title=title,xlabel='Fitted profile mean',ylabel='Standardized residual')
 a=axes[i,1];a.stem(np.arange(1,len(d)+1),d.cooks_distance,basefmt=' ')
 a.set(title='Profile influence',xlabel='Profile index',ylabel="Cook's distance")
fig.tight_layout();fig.savefig(out/'18_Hill_diagnostics.pdf');plt.close(fig)
print('Figure B-D rendered at 600 dpi with panel D significance; panel A remains separate.')
