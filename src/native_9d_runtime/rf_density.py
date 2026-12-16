"""Bounded positive tree tilt of a full-support geometric4 proposal.
Classifier logits define a new density model, not clipped importance weights.
The exact exported finite trees give global finite tilt bounds. Remaining
normalization is independently integrated over the known Gaussian proposal.
"""
import numpy as np
from scipy.special import logsumexp
from . import precessing_recovery as p

def features(x,f):
 from . import geometric_density_v4 as gd
 y=gd.forward(x,f);q=p.q_from_eta(x[:,1]);a=np.linalg.norm(x[:,2:5],axis=1);b=np.linalg.norm(x[:,5:8],axis=1);chi=(x[:,4]+q*x[:,7])/(1+q);cp=np.maximum(np.linalg.norm(x[:,2:4],axis=1),q*(4*q+3)/(4+3*q)*np.linalg.norm(x[:,5:7],axis=1))
 return np.column_stack([y[:,:5],np.sin(y[:,5]),np.cos(y[:,5]),y[:,6:],a,b,chi,cp])

def logratio(x,f):
 rf=f.get('rf_correction')
 if rf is None:return np.zeros(len(x))
 v=features(x,f).astype(np.float32);out=np.full(len(x),rf['baseline_logodds'])
 for tree in rf['trees']:
  feat=np.array(tree['feature']);threshold=np.array(tree['threshold']);left=np.array(tree['left']);right=np.array(tree['right']);value=np.array(tree['value']);node=np.zeros(len(x),int)
  for depth in range(rf['max_depth']+1):
   active=feat[node]>=0
   if not active.any():break
   ids=np.flatnonzero(active);j=node[ids];node[ids]=np.where(v[ids,feat[j]]<=threshold[j],left[j],right[j])
  if(np.array(tree['feature'])[node]>=0).any():raise ValueError('Tree depth mismatch')
  out+=rf['learning_rate']*value[node]
 return out

def export(model,n):
 trees=[];lower=upper=float(np.log(model.init_.class_prior_[1]/model.init_.class_prior_[0]))
 for est in model.estimators_[:n,0]:
  t=est.tree_;val=t.value[:,0,0];leaf=t.children_left<0;trees.append({'feature':t.feature.tolist(),'threshold':t.threshold.tolist(),'left':t.children_left.tolist(),'right':t.children_right.tolist(),'value':val.tolist()});lower+=model.learning_rate*float(val[leaf].min());upper+=model.learning_rate*float(val[leaf].max())
 return {'schema':'finite-gradient-boosted-log-density-ratio-v1','feature_definition':'geometric4 nonredundant chart with circular sin/cos azimuth, plus derived spin magnitudes, chi_eff and chi_p for a scalar correction; these predictors do not redefine the physical measure','baseline_logodds':float(np.log(model.init_.class_prior_[1]/model.init_.class_prior_[0])),'learning_rate':model.learning_rate,'max_depth':model.max_depth,'trees':trees,'global_log_tilt_lower_bound':lower,'global_log_tilt_upper_bound':upper,'scope':'positive finite-tree density correction; uncapped downstream importance weights; posterior normalization required'}

def fit_correction(f,x,w,training,tuning):
 from sklearn.ensemble import GradientBoostingClassifier
 from . import geometric_density_v4 as gd
 xx=gd.draw_unconditioned(f,100000,910);xx=xx[gd.support(xx,f)];xx=xx[:40000];a=features(x[training],f);b=features(xx,f);v=np.vstack([a,b]);labels=np.r_[np.ones(len(a)),np.zeros(len(b))];weights=np.r_[p.normalize(w[training])*len(v)/2,np.ones(len(b))*len(v)/(2*len(b))]
 clf=GradientBoostingClassifier(n_estimators=400,learning_rate=.04,max_depth=2,min_samples_leaf=120,random_state=911,subsample=.8).fit(v,labels,sample_weight=weights)
 proposal=gd.draw_unconditioned(f,65536,912);proposal=proposal[gd.support(proposal,f)];base=gd.WrappedDensity(f).logposterior(x[tuning]);wt=p.normalize(w[tuning]);bestscore=float(wt@base);best=None;records=[{'trees':0,'tuning_native_log_score':bestscore}]
 staged={i:z for i,z in enumerate(clf.staged_decision_function(v[:200]),1)if i in [100,200,400]}
 for n in [100,200,400]:
  rf=export(clf,n);ff=dict(f,rf_correction=rf);pred=logratio(x[training][:200],ff)
  if np.max(abs(pred-staged[n].ravel()))>1e-10:raise ValueError('Exported tree predictions disagree with sklearn')
  lr=logratio(proposal,ff);logmean=logsumexp(lr)-np.log(len(lr));score=float(wt@(base+logratio(x[tuning],ff)-logmean));records.append({'trees':n,'tuning_native_log_score':score,'baseline_conditional_log_tilt_integral':float(logmean)})
  if score>bestscore:bestscore=score;best=rf
 f['rf_selection']={'candidates':records,'rule':'tuning-only native posterior weighted log score; final original-group holdout untouched','training_original_groups_only':True,'classifier_proposal_seed':910,'normalization_probe_seed':912,'exact_export_prediction_check':'max abs difference <1e-10'}
 if best is not None:f['rf_correction']=best
 return f
