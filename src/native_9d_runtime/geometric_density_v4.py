"""Full-9D wrapped-geometric4 posterior density / declared native prior.

Physical coordinates: source Mc, eta, six L-frame Cartesian spins, redshift.
The likelihood retains the native conditional prior on remaining extrinsics
and tides. It is not a new waveform calculation or a prior-invariant nuisance
marginal. The geometric4 Jacobian is explicit; it does not change the prior.
"""
import numpy as np
from scipy.special import expit,logit,logsumexp
from . import native
from . import precessing_recovery as p
from . import rf_transverse_spin as geo
SCHEMA='precessing-geometric4-joint9d-density-ratio-v1'
COORDS=['mc_source','eta','s1x','s1y','s1z','s2x','s2y','s2z','redshift']
def from_detector(x):
 x=np.array(x,copy=True);z=native.dl_to_z(1/x[:,8]);x[:,0]/=1+z;x[:,8]=z;return x
def to_detector(x):
 y=np.array(x,copy=True);y[:,0]*=1+x[:,8];y[:,8]=1/native.z_to_dl(x[:,8]);return y
def physical_support(x,f):
 """Closed native domain; distinct from the open invertible chart."""
 b=f['bounds'];d=np.array(x,copy=True);d[:,0]*=1+x[:,8]
 return p.support(d[:,:8],b)&(x[:,8]>=f['z_min'])&(x[:,8]<=f['z_max'])
def support(x,f):
 b=f['bounds'];d=np.array(x,copy=True);d[:,0]*=1+x[:,8]
 q=p.q_from_eta(x[:,1]);w1=1/(1+q)**2;w2=q*q*w1;T=w1[:,None]*x[:,2:4]+w2[:,None]*x[:,5:7]
 return p.support(d[:,:8],b)&(q>b['q_min'])&(q<b['q_max'])&(x[:,1]<.25)&(abs(x[:,4])<b['spin_caps'][0])&(abs(x[:,7])<b['spin_caps'][1])&(np.sum(x[:,2:5]**2,axis=1)>0)&(np.sum(x[:,5:8]**2,axis=1)>0)&(np.sum(T*T,axis=1)>0)&(x[:,8]>f['z_min'])&(x[:,8]<f['z_max'])
def forward(x,f):
 b=f['bounds'];q=p.q_from_eta(x[:,1]);md=x[:,0]*(1+x[:,8]);m1=md*(1+q)**.2/q**.6;m2=m1*q;g=geo.geometric4(m1,m2,x[:,2:5],x[:,5:8],frequency=f['frequency']);angle=(g[:,1]-f['azimuth_offset']+np.pi)%(2*np.pi)-np.pi
 with np.errstate(divide='ignore',invalid='ignore'):
  log_mass=np.log(x[:,0])
  if f.get('mass_chart')=='log_detector_chirp_mass':log_mass+=np.log1p(x[:,8])
  return np.column_stack([log_mass,logit((q-b['q_min'])/(b['q_max']-b['q_min'])),np.arctanh(x[:,4]/b['spin_caps'][0]),np.arctanh(x[:,7]/b['spin_caps'][1]),np.log(g[:,0]),angle,g[:,2:],logit((x[:,8]-f['z_min'])/(f['z_max']-f['z_min']))])
def inverse(y,f):
 if f.get('mass_chart')=='log_detector_chirp_mass':
  # Undo the unit-determinant shear while keeping physical coordinates in source mass.
  y=np.array(y,copy=True)
  z=f['z_min']+(f['z_max']-f['z_min'])*expit(y[:,8])
  y[:,0]-=np.log1p(z)
 b=f['bounds'];q=b['q_min']+(b['q_max']-b['q_min'])*expit(y[:,1]);mc=np.exp(np.clip(y[:,0],-700,700));z=f['z_min']+(f['z_max']-f['z_min'])*expit(y[:,8]);z1=b['spin_caps'][0]*np.tanh(y[:,2]);z2=b['spin_caps'][1]*np.tanh(y[:,3]);g=np.column_stack([np.exp(np.clip(y[:,4],-700,700)),y[:,5]+f['azimuth_offset'],y[:,6:8]]);m1=mc*(1+z)*(1+q)**.2/q**.6
 s1,s2=geo.geometric4_inverse(m1,m1*q,z1,z2,g,frequency=f['frequency']);return np.column_stack([mc,p.eta(q),s1,s2,z])
def log_jacobian(x,f):
 b=f['bounds'];q=p.q_from_eta(x[:,1]);y=forward(x,f);dqdt=(q-b['q_min'])*(b['q_max']-q)/(b['q_max']-b['q_min']);d1=b['spin_caps'][0]*(1-(x[:,4]/b['spin_caps'][0])**2);d2=b['spin_caps'][1]*(1-(x[:,7]/b['spin_caps'][1])**2);dz=(x[:,8]-f['z_min'])*(f['z_max']-x[:,8])/(f['z_max']-f['z_min']);h2=(1+q**4)/(1+q)**4
 with np.errstate(divide='ignore',invalid='ignore'):return -np.log(x[:,0])-p.log_jac(q)-np.log(dqdt)-np.log(d1)-np.log(d2)+np.log(h2)-2*y[:,4]-np.log(dz)
def log_native_prior(x,f):
 q=p.q_from_eta(x[:,1]);dl=native.z_to_dl(x[:,8]);dd=dl/(1+x[:,8])+(1+x[:,8])*299792.458/native.C.H(x[:,8]).value
 # Redshift defines support. The inverse distance map can round just beyond its own endpoints.
 distance=f['bounds']['distance']
 prior_dl=np.clip(dl,distance['dl_min'],distance['dl_max'])
 with np.errstate(divide='ignore',invalid='ignore'):
  out=np.log(x[:,0])-1.2*np.log(q)+.4*np.log1p(q)-p.log_jac(q)+2*np.log1p(x[:,8])-np.log(np.sum(x[:,2:5]**2,axis=1))-np.log(np.sum(x[:,5:8]**2,axis=1))+native.logpdl(prior_dl,distance)+np.log(dd)
 return np.where(physical_support(x,f),out,-np.inf)
class WrappedDensity:
 def __init__(self,f):
  self.f=f;self.parts=[]
  for weight,mu,cov in zip(f['density']['weights'],f['density']['means'],f['density']['covariances']):
   mu=np.array(mu);cov=np.array(cov);ix=[j for j in range(9)if j!=5];cv=cov[np.ix_(ix,ix)];L=np.linalg.cholesky(cv);slope=np.linalg.solve(cv,cov[ix,5]);variance=cov[5,5]-cov[5,ix]@slope
   if variance<=0:raise ValueError('Nonpositive wrapped conditional variance')
   self.parts.append((np.log(weight),mu,L,slope,np.sqrt(variance),int(np.ceil(8*np.sqrt(variance)/(2*np.pi)))+1))
 def latent_logpdf(self,y):
  ix=[j for j in range(9)if j!=5];terms=[]
  for logw,mu,L,slope,sd,K in self.parts:
   dx=y[:,ix]-mu[ix];v=np.linalg.solve(L,dx.T).T;mean=mu[5]+dx@slope;center=np.rint((mean-y[:,5])/(2*np.pi));theta_terms=[]
   for k in range(-K,K+1):theta_terms.append(-.5*((y[:,5]+2*np.pi*(center+k)-mean)/sd)**2)
   terms.append(logw-.5*(8*np.log(2*np.pi)+2*np.log(np.diag(L)).sum()+np.sum(v*v,axis=1))+logsumexp(theta_terms,axis=0)-np.log(sd*np.sqrt(2*np.pi)))
  return logsumexp(terms,axis=0)
 def logposterior(self,x):
  out=np.full(len(x),-np.inf);ok=support(x,self.f)
  if ok.any():
   from .rf_density import logratio
   out[ok]=self.latent_logpdf(forward(x[ok],self.f))+log_jacobian(x[ok],self.f)+logratio(x[ok],self.f)-np.log(self.f.get('posterior_normalization',self.f['posterior_support_probability']))
  return out
 def loglikelihood(self,x):
  out=np.full(len(x),-np.inf);ok=support(x,self.f)
  if ok.any():out[ok]=self.logposterior(x[ok])-log_native_prior(x[ok],self.f)
  return out
def draw_unconditioned(f,n,seed):
 """Draw the normalized wrapped-Gaussian proposal, before support/tree tilt."""
 rng=np.random.default_rng(seed);g=f['density'];labels=rng.choice(len(g['weights']),n,p=g['weights']);y=np.empty((n,9))
 for j,(mu,cov)in enumerate(zip(g['means'],g['covariances'])):
  ix=np.flatnonzero(labels==j)
  if len(ix):y[ix]=rng.multivariate_normal(mu,cov,len(ix))
 return inverse(y,f)

def sample_importance(f,n=262144,seed=0):
 """Return native-posterior proposal points and uncapped normalized weights.
 These are weighted points, not independent draws from the corrected model.
 """
 from .rf_density import logratio
 x=draw_unconditioned(f,n,seed);ok=support(x,f);x=x[ok];lr=logratio(x,f);w=np.exp(lr-logsumexp(lr))
 return x,w,{'proposal_draws':n,'physical_proposals':len(x),'true_importance_ESS':p.ess(w),'measure':'declared native joint posterior'}
