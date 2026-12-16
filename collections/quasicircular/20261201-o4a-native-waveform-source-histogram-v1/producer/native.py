"""Verified native full-spin priors and exact distance-measure conversions."""
import re
from functools import lru_cache
import numpy as np
from scipy.interpolate import PchipInterpolator
from astropy.cosmology import FlatLambdaCDM, Planck15
C=FlatLambdaCDM(H0=67.9,Om0=.3065,Tcmb0=0)
def text(x):return ' '.join(map(str,x))if isinstance(x,list)else str(x)
def number(s,key):
 m=re.search(r'\b'+key+r'\s*=\s*([-+0-9.eE]+)',text(s))
 if not m:raise ValueError('Missing native prior field '+key)
 return float(m.group(1))
def distance(source):
 s=source['settings'];p=text(s.get('priors/analytic/luminosity_distance',''))
 if 'UniformSourceFrame('in p:
  if 'H0=67.9'in p and 'Om0=0.3065'in p:cosmo=C
  elif 'H0=67.7'in p and 'Om0=0.307'in p:cosmo=Planck15
  else:raise ValueError('Unverified native distance cosmology: '+p)
  lo,hi=number(p,'minimum'),number(p,'maximum');kind='source_time';proof=p
 elif 'PowerLaw('in p and number(p,'alpha')==2:
  lo,hi=number(p,'minimum'),number(p,'maximum');kind='DL_squared';cosmo=C;proof=p
 elif not p and 'config_file/engine/approx'in s and source.get('authority')!='NoahManning':
  flags=['distance-prior-uniform','distance-prior-comoving-volume','malmquistprior','margdist-comoving']
  if any('config_file/engine/'+flag in s for flag in flags):raise ValueError('Unsupported LALInference distance-prior override')
  lo=float(text(s.get('config_file/engine/distance-min',1)));hi=float(text(s.get('config_file/engine/distance-max',2000)));kind='DL_squared';cosmo=C
  proof={'source':'LALInferenceInitCBC.c Dmin=1,Dmax=2000; engine overrides honored; LALInferencePrior.c volume prior unless overridden','URLs':['https://lscsoft.docs.ligo.org/lalsuite/dev/lalinference/_l_a_l_inference_init_c_b_c_8c_source.html','https://lscsoft.docs.ligo.org/lalsuite/dev/lalinference/_l_a_l_inference_prior_8c_source.html'],'default_fields':[key for key in ['distance-min','distance-max']if 'config_file/engine/'+key not in s],'execution_revision':'Historical executed binary not bound; reconstructed documented native contract, separately scoped'}
 elif source.get('authority')=='NoahManning':
  lo=float(text(s.get('config_file/engine/distance-min',1)));hi=s.get('config_file/engine/distance-max')
  if hi is None:raise ValueError('Noah native distance ceiling requires generating ILE proof')
  hi=float(text(hi));kind='source_time';cosmo=C;proof='Noah generating native cosmo_sourceframe plus engine distance bounds'
 else:raise ValueError('Unverified native distance measure: '+p)
 if not 0<lo<hi:raise ValueError('Nonpositive or unbounded native distance interval')
 dl=np.geomspace(lo,hi,8193);zg=np.expm1(np.linspace(0,np.log1p(20),100001));dg=cosmo.luminosity_distance(zg).value
 z=PchipInterpolator(dg,zg)(dl)
 if kind=='source_time':
  dd=dl/(1+z)+(1+z)*299792.458/cosmo.H(z).value;pdf=cosmo.differential_comoving_volume(z).value/(1+z)/dd
 else:pdf=dl**2
 pdf/=np.trapz(pdf,dl)
 return {'dl_min':lo,'dl_max':hi,'kind':kind,'proof':proof,'dl':dl.tolist(),'log_pdf_dl':np.log(pdf).tolist(),'coordinate_cosmology':'FlatLambdaCDM67.9/.3065/Tcmb0'}
def logpdl(dl,p):
 dl=np.asarray(dl)
 with np.errstate(divide='ignore'):v=np.interp(np.log(dl),np.log(p['dl']),p['log_pdf_dl'])
 return np.where((dl>=p['dl_min'])&(dl<=p['dl_max']),v,-np.inf)
@lru_cache(maxsize=1)
def _coordinate_inverse():
 g=np.expm1(np.linspace(0,np.log1p(20),100001));d=C.luminosity_distance(g).value
 return PchipInterpolator(d,g)
def dl_to_z(dl):return _coordinate_inverse()(dl)
def z_to_dl(z):return C.luminosity_distance(z).value
