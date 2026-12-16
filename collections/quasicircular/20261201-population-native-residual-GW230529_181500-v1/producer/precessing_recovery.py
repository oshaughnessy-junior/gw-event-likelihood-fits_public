"""Eight-detector-coordinate legacy-NAL recovery on native sampling measures.
No covariance/structural screen alone confers scientific acceptance.
"""
import numpy as np
from scipy.special import logsumexp,ndtr,log_ndtr,rel_entr
from scipy.stats import truncnorm,multivariate_normal,gaussian_kde
COORDS=['mc_detector','eta','s1x','s1y','s1z','s2x','s2y','s2z']

def q_from_eta(e):return 2*e/(1-2*e+np.sqrt(np.maximum(1-4*e,0)))
def eta(q):return q/(1+q)**2
def log_jac(q):return np.log1p(-q)-3*np.log1p(q)
def normalize(w):
 w=np.asarray(w,float)
 if not np.isfinite(w).all()or(w<0).any()or w.sum()<=0:raise ValueError('Invalid uncapped weights')
 return w/w.sum()
def ess(w,g=None):
 w=normalize(w)
 if g is not None:
  _,idx=np.unique(g,return_inverse=True);w=np.bincount(idx,weights=w)
 return float(1/(w@w))
def support(x,b):
 mc,e=x[:,:2].T;q=q_from_eta(e);m1=mc*(1+q)**.2/q**.6;m2=q*m1
 good=np.isfinite(x).all(1)&(mc>0)&(e>0)&(e<=.25)&(q>=b['q_min'])&(q<=b['q_max'])
 for arr,name in [(mc,'mc_det'),(m1,'m1_det'),(m2,'m2_det'),(m1+m2,'mtotal_det')]:
  lo=b.get(name+'_min');hi=b.get(name+'_max')
  if lo is not None:good&=arr>=lo
  if hi is not None:good&=arr<=hi
 for j in [0,1]:good&=np.sum(x[:,2+3*j:5+3*j]**2,axis=1)<=b['spin_caps'][j]**2
 return good

def log_prior_q(x,b):
 q=q_from_eta(x[:,1]);a=np.sum(x[:,2:5]**2,axis=1);c=np.sum(x[:,5:8]**2,axis=1)
 with np.errstate(divide='ignore',invalid='ignore'):
  lp=np.log(x[:,0])-1.2*np.log(q)+.4*np.log1p(q)-np.log(a)-np.log(c)
 return np.where(support(x,b),lp,-np.inf)
def modifier(x,kind):
 if kind=='none':return np.ones(len(x))
 q=q_from_eta(x[:,1]);chi=(x[:,4]+q*x[:,7])/(1+q)
 return np.exp(-.5*(chi/.2)**2)
def model_logshape(x,f,b):
 a=np.asarray(f['mean']);cov=np.asarray(f['cov']);sd=np.sqrt(np.diag(cov));C=cov/np.outer(sd,sd)
 y=(x-a)/sd;v=np.linalg.solve(np.linalg.cholesky(C),y.T).T
 return np.where(support(x,b)&np.all((x>=np.array(f['limits'])[:,0])&(x<=np.array(f['limits'])[:,1]),axis=1),-.5*np.sum(v*v,axis=1),-np.inf)

def log_interval(a,b):
 if a>=b:raise ValueError('Empty Gaussian interval')
 lo,hi=(log_ndtr(-a),log_ndtr(-b))if a>0 else(log_ndtr(b),log_ndtr(a))
 return float(lo+np.log(-np.expm1(hi-lo)))
def draw_conditional(mu,cov,n,lo,hi,rng):
 sd=np.sqrt(cov[1,1]);q=truncnorm.rvs((lo-mu[1])/sd,(hi-mu[1])/sd,loc=mu[1],scale=sd,size=n,random_state=rng)
 ix=[j for j in range(len(mu))if j!=1];slope=cov[ix,1]/cov[1,1]
 residual=cov[np.ix_(ix,ix)]-np.outer(cov[ix,1],cov[1,ix])/cov[1,1]
 out=np.empty((n,len(mu)));out[:,1]=q
 out[:,ix]=mu[ix]+(q-mu[1])[:,None]*slope+rng.multivariate_normal(np.zeros(len(ix)),residual,n)
 return out

def conditional_pdf(x,mu,cov,lo,hi):
 sd=np.sqrt(cov[1,1]);z=log_interval((lo-mu[1])/sd,(hi-mu[1])/sd)
 return multivariate_normal.logpdf(x,mu,cov)-z

def proposal(x,w,f,b,n,seed):
 rng=np.random.default_rng(seed);w=normalize(w);y=x.copy();y[:,1]=q_from_eta(y[:,1]);mu=w@y;dx=y-mu
 cov=(dx*w[:,None]).T@dx;cov+=np.diag(np.diag(cov))*1e-8
 mean=np.array(f['mean']);C=np.array(f['cov']);limits=np.array(f['limits'])
 qlo=max(b['q_min'],float(q_from_eta(max(limits[1,0],1e-12))));qhi=min(b['q_max'],float(q_from_eta(min(limits[1,1],.25))))
 mc0=max(b['mc_det_min'],limits[0,0],1e-12);mc1=min(b['mc_det_max'],limits[0,1])
 if not qlo<qhi or not mc0<mc1:raise ValueError('Empty common model domain')
 labels=rng.choice(3,n,p=[.4,.4,.2]);u=np.empty((n,8))
 m=labels==0;u[m]=draw_conditional(mu,cov,int(m.sum()),qlo,qhi,rng)
 m=labels==1;part=draw_conditional(mean,C,int(m.sum()),eta(qlo),eta(qhi),rng);part[:,1]=q_from_eta(part[:,1]);u[m]=part
 m=labels==2;nn=int(m.sum());u[m,0]=rng.uniform(mc0,mc1,nn);u[m,1]=rng.uniform(qlo,qhi,nn)
 for j in [0,1]:
  direction=rng.normal(size=(nn,3));direction/=np.linalg.norm(direction,axis=1)[:,None]
  u[np.flatnonzero(m),2+3*j:5+3*j]=direction*rng.uniform(0,b['spin_caps'][j],nn)[:,None]
 xx=u.copy();xx[:,1]=eta(u[:,1])
 lp0=conditional_pdf(u,mu,cov,qlo,qhi)
 lp1=conditional_pdf(xx,mean,C,eta(qlo),eta(qhi))+log_jac(u[:,1])
 with np.errstate(divide='ignore'):
  lps=-np.log((mc1-mc0)*(qhi-qlo))-np.log(4*np.pi*b['spin_caps'][0]*np.sum(u[:,2:5]**2,axis=1))-np.log(4*np.pi*b['spin_caps'][1]*np.sum(u[:,5:8]**2,axis=1))
 inside=(u[:,0]>=mc0)&(u[:,0]<=mc1)&(u[:,1]>=qlo)&(u[:,1]<=qhi)
 for j in [0,1]:inside&=np.sum(u[:,2+3*j:5+3*j]**2,axis=1)<=b['spin_caps'][j]**2
 lps=np.where(inside,lps,-np.inf)
 lh=logsumexp(np.stack([np.log(.4)+lp0,np.log(.4)+lp1,np.log(.2)+lps]),axis=0)
 return xx,lh

def weighted_ks(a,w,b):
 i=np.argsort(a);a=a[i];w=normalize(w[i]);F=np.cumsum(w);b=np.sort(b);G=np.searchsorted(b,a,side='right')/len(b)
 j=np.searchsorted(a,b,side='right');H=np.r_[0,F][j];U=np.arange(1,len(b)+1)/len(b)
 return float(max(abs(F-G).max(),abs(F-w-G).max(),abs(H-U).max(),abs(H-U+1/len(b)).max()))
def observables(x,geo,frequency):
 q=q_from_eta(x[:,1]);m1=x[:,0]*(1+q)**.2/q**.6;m2=m1*q
 s1=x[:,2:5];s2=x[:,5:8];g=geo.geometric4(m1,m2,s1,s2,frequency=frequency)
 chi=(s1[:,2]+q*s2[:,2])/(1+q)
 cp=np.maximum(np.linalg.norm(s1[:,:2],axis=1),q*(4*q+3)/(4+3*q)*np.linalg.norm(s2[:,:2],axis=1))
 return np.column_stack([x,chi,cp,np.linalg.norm(s1,axis=1),np.linalg.norm(s2,axis=1),g[:,0],np.sin(g[:,1]),np.cos(g[:,1]),g[:,2:]])
NAMES=COORDS+['chi_eff','chi_p','spin1_magnitude','spin2_magnitude','geometric4_radius','sin_geometric4_azimuth','cos_geometric4_azimuth','geometric4_residual_parallel','geometric4_residual_perpendicular']
def comparison(x,w,groups,y,geo,freq):
 w=normalize(w);effective=ess(w,groups);xx=observables(x,geo,freq);yy=observables(y,geo,freq)
 ks=[weighted_ks(xx[:,j],w,yy[:,j])for j in range(xx.shape[1])]
 center=w@x;sd=np.sqrt(w@((x-center)**2));directions=np.random.default_rng(902).normal(size=(32,8));directions/=np.linalg.norm(directions,axis=1)[:,None]
 pk=[weighted_ks(((x-center)/sd)@v,w,((y-center)/sd)@v)for v in directions]
 reasons=[]
 if effective<1000:reasons.append('intrinsic_group_ESS_lt_1000')
 if max(ks)>.05:reasons.append('native_or_precession_observable_KS_gt_0.05')
 if max(pk)>.07:reasons.append('projected_KS_gt_0.07')
 js={}
 if max(ks)<=.05 and max(pk)<=.07:
  rng=np.random.default_rng(71);a=xx[rng.choice(len(xx),4000,p=w)];bb=yy[rng.choice(len(yy),4000)]
  for j,name in enumerate(NAMES):
   lo=min(np.quantile(a[:,j],.0005),np.quantile(bb[:,j],.0005));hi=max(np.quantile(a[:,j],.9995),np.quantile(bb[:,j],.9995));grid=np.linspace(lo,hi,512)
   p=gaussian_kde(a[:,j])(grid);q=gaussian_kde(bb[:,j])(grid);p/=p.sum();q/=q.sum();m=(p+q)/2
   js[name]=float(.5*(rel_entr(p,m).sum()+rel_entr(q,m).sum())/np.log(2))
  if max(js.values())>.03:reasons.append('marginal_JS_gt_0.03_bits')
 return {'status':'pass'if not reasons else'fail','reference_intrinsic_group_ESS':effective,'marginal_KS':dict(zip(NAMES,ks)),
         'projected_KS':pk,'marginal_JS_bits':js,'JS_note':'Evaluated only when KS gates pass; never accepted without JS evaluation','reasons':reasons}
