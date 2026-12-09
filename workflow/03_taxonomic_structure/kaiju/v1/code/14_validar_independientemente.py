#!/usr/bin/env python3
"""Independent NumPy/SciPy validation against R results; accepts matrix, tables, output."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

matrix,root,output=map(Path,sys.argv[1:4]);checks=[]
def read(name):return pd.read_csv(root/(name+'.csv'))
def check(name,a,b,atol=1e-8):
    a,b=np.asarray(a,float),np.asarray(b,float)
    checks.append(dict(check=name,passed=bool(np.allclose(a,b,atol=atol,rtol=1e-8)),max_abs_difference=float(np.max(np.abs(a-b)))))
def design(m,cols):
    return np.column_stack([np.ones(len(m))]+[m[[c]].to_numpy(float) if c=='ECI_PC1' else pd.get_dummies(m[c],drop_first=True,dtype=float).to_numpy() for c in cols])
def projector(x):return x@np.linalg.pinv(x)
def stats_from_gram(g,xf,xr):
    hf,hr=projector(xf),projector(xr);r0,r1=np.linalg.matrix_rank(xr),np.linalg.matrix_rank(xf)
    ss=np.sum((hf-hr)*g);res=np.sum((np.eye(len(g))-hf)*g)
    total=np.sum((np.eye(len(g))-np.ones_like(g)/len(g))*g)
    return ss/total,(ss/(r1-r0))/(res/(len(g)-r1))
def adj(y,x):
    res=y-projector(x)@y
    return 1-np.sum(res**2)/np.sum((y-y.mean(0))**2)*(len(y)-1)/(len(y)-np.linalg.matrix_rank(x))

m=read('metadata_analysis');pm=read('profile_metadata')
df=pd.read_csv(matrix,sep='\t',dtype={'taxon_id':str}).set_index('taxon_id')
x=df.loc[:,m.sample_id].to_numpy(float).T;z=np.log1p(x);z-=z.mean(1,keepdims=True)
g=z@z.T;xf=design(m,['locality','depth_cm','restoration4']);xr=design(m,['locality','depth_cm'])
r2,f=stats_from_gram(g,xf,xr);orig=read('kaiju_full_composition').query("term=='restoration4'").iloc[0]
check('PERMANOVA F and R2',[f,r2],[orig.F,orig.R2])
p=read('permutations_51').to_numpy(int)-1
hr=projector(xr);er=np.eye(len(m))-hr
# Whole-profile permutations preserve all nuisance columns. Their reduced-model
# fits are invariant; raw-response and reduced-residual permutations coincide.
check('Permutation design preserves nuisance matrix',np.stack([xr[i] for i in p]),np.repeat(xr[None,:,:],len(p),axis=0))
fp=np.array([stats_from_gram(g[np.ix_(i,i)],xf,xr)[1] for i in p])
pv=(1+np.sum(fp>=f-np.sqrt(np.finfo(float).eps)))/(1+len(fp))
check('PERMANOVA permutation P',pv,orig.p_value)
prob=x/x.sum(1,keepdims=True);lp=np.zeros_like(prob);np.log(prob,out=lp,where=prob>0)
hill=pd.DataFrame({'q0_richness':(x>0).sum(1),'q1_exp_shannon':np.exp(-(prob*lp).sum(1)), 'q2_inverse_simpson':1/(prob**2).sum(1),'profile_id':m.profile_id})
metrics=list(hill.columns[:3]);hp=hill.groupby('profile_id')[metrics].mean().loc[pm.profile_id]
rh=read('kaiju_hill_profiles').set_index('profile_id').loc[pm.profile_id]
check('Hill profile means',hp,rh[metrics])
xp=design(pm,['locality','restoration4']);xpr=design(pm,['locality']);hpr=projector(xpr)
pp=read('permutations_17').to_numpy(int)-1
tests=read('kaiju_hill_tests').query("role=='primary'").set_index('response');pvals=[]
for metric in metrics:
    y=hp[[metric]].to_numpy();_,ff=stats_from_gram(y@y.T,xp,xpr)
    fits=hpr@y;res=y-fits
    fnull=np.array([stats_from_gram((fits+res[i])@(fits+res[i]).T,xp,xpr)[1] for i in pp])
    pvalue=(1+(fnull>=ff).sum())/(len(pp)+1);pvals.append(pvalue)
    check(metric+' F P',[ff,pvalue],tests.loc[metric,['F','p_value']])
check('Hill BH',stats.false_discovery_control(pvals),tests.loc[metrics,'q_BH'])
vp=read('kaiju_full_varpart');vold=read('kraken_full_varpart')
for depth in [5,20,40]:
    sel=m.depth_cm.eq(depth).to_numpy();md=m.loc[sel];yy=z[sel];fields=['restoration4','ECI_PC1','locality']
    a=adj(yy,design(md,fields))
    for field in fields:
        value=a-adj(yy,design(md,[v for v in fields if v!=field]))
        check(f'Variance partition {depth}cm {field}',value,vp[(vp.depth_cm==depth)&(vp.component==field)].unique_adjusted_R2)
    check(f'Display shares sum to 100 at {depth}cm',vp[vp.depth_cm==depth].relative_share_percent.sum(),100)
# PCoA geometry and axis variance, without depending on arbitrary axis signs.
zc=z-z.mean(0);ev,vec=np.linalg.eigh(zc@zc.T);ii=np.argsort(ev)[::-1];ev,vec=ev[ii],vec[:,ii]
coords=vec[:,:2]*np.sqrt(ev[:2]);scores=read('kaiju_full_pcoa')
for k,col in enumerate(['PCoA1','PCoA2']):
    sign=np.sign(np.dot(coords[:,k],scores[col]));check('PCoA '+col,coords[:,k]*sign,scores[col],1e-7)
check('PCoA explained fractions',ev[:2]/ev[ev>0].sum(),scores.iloc[0][['PCoA1_variance','PCoA2_variance']])
# Independent central-moment BC and Hartigan dip implementation for all taxa.
from diptest import diptest
eligible=((x>0).sum(0)>=5)&(x.sum(0)>=20);screen_z=np.log1p(x[:,eligible]);screen_z-=screen_z.mean(1,keepdims=True)
sd=screen_z.std(0,ddof=1);screen_z=screen_z[:,sd>=.05]
centered=screen_z-screen_z.mean(0);m2=(centered**2).mean(0)
bc=((centered**3).mean(0)**2/m2**3+1)/((centered**4).mean(0)/m2**2)
dt=np.array([diptest(screen_z[:,j]) for j in range(screen_z.shape[1])]);q=stats.false_discovery_control(dt[:,1])
rm=read('kaiju_screen_metrics')
check('Bimodality BC',bc,rm.BC);check('Hartigan dip statistics',dt[:,0],rm.dip)
check('Hartigan dip P',dt[:,1],rm.p);check('Hartigan dip BH',q,rm.q_BH)
check('Number of candidates',np.sum((bc>.555)&(q<=.05)),rm.candidate.sum())
report={'all_passed':all(c['passed'] for c in checks),'n_checks':len(checks),'checks':checks}
output.write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
if not report['all_passed']:raise SystemExit('Independent verification failed')
