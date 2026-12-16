"""Experimental joint aligned/redshift fitting; no population model is assumed.

The low-level component/mixture functions fit already chosen probability weights.
fit_likelihood_mixture converts explicitly prior-divided likelihood-measure weights
to the common-baseline density used by the frozen aligned_redshift evaluator.
Native support is retained; numerical fitting never grants catalog acceptance.
"""
import numpy as np
from scipy.cluster.vq import kmeans2,vq
from scipy.special import logsumexp
from aligned_redshift import SCHEMA,ETA_SCHEMA,component_logpdf,log_mass_jacobian,rho0,support


def _training_data(x,w,analysis_support,mass_chart,bounded_mass_coordinate):
    x=np.asarray(x,float);w=np.array(w,dtype=float,copy=True)
    if x.ndim!=2 or x.shape[1]!=4 or len(x)<12 or w.shape!=(len(x),):
        raise ValueError('Expected paired N-by-4 source coordinates and N weights, N>=12')
    if not np.isfinite(x).all()or not np.isfinite(w).all()or np.any(w<0)or w.sum()<=0:
        raise ValueError('Coordinates and nonnegative positive-total weights must be finite')
    if mass_chart not in ['source','detector']or bounded_mass_coordinate not in ['eta','delta']:
        raise ValueError('Unsupported conditional mass or bounded-mass chart')
    if any(key not in analysis_support for key in ['amax','q_min','q_max','z_min','z_max']):
        raise ValueError('Explicit native spin, mass-ratio and redshift support is required')
    if not 0<=analysis_support['q_min']<analysis_support['q_max']<=1 or not 0<analysis_support['amax']<=1:
        raise ValueError('Invalid native spin or mass-ratio support')
    if analysis_support['z_min']is None or analysis_support['z_min']<0 or analysis_support['z_max']is None or analysis_support['z_max']<=analysis_support['z_min']:
        raise ValueError('Finite ordered native redshift bounds are required')
    if not support(x,{'analysis_support':analysis_support}).all():
        raise ValueError('Input rows violate native support; no rows are silently dropped')
    if np.any(x[:,1]>=.25):
        raise ValueError('The eta chart has a singular equal-mass Jacobian; provide interior paired rows')
    return x,w/w.sum()


def fit_component(x,w,analysis_support,mass_chart='source',bounded_mass_coordinate='eta'):
    from bounded2d_fit import fit as fit_bounded
    x,w=_training_data(x,w,analysis_support,mass_chart,bounded_mass_coordinate)
    w=np.asarray(w,float);w/=w.sum();lo,hi=[analysis_support.get(k)if analysis_support.get(k)is not None else d for k,d in [('q_min',0.),('q_max',1.)]]
    eta_bounds=[lo/(1+lo)**2,hi/(1+hi)**2]
    if bounded_mass_coordinate=='delta':
        dlo,dhi=np.sqrt(max(0,1-4*eta_bounds[1])),np.sqrt(max(0,1-4*eta_bounds[0]));solver_axis=np.sqrt(np.maximum(1-4*x[:,1],0))/4;solver_bounds=[dlo/4,dhi/4]
    else:solver_axis=x[:,1];solver_bounds=eta_bounds
    fit_x=np.column_stack([x[:,0],solver_axis,x[:,2]])
    b=fit_bounded(fit_x,w,chi_bound=analysis_support.get('amax',.99),eta_bounds=solver_bounds,order=64,check_order=96)
    if bounded_mass_coordinate=='delta':
        b['fit_bounded_mass_bounds']=[float(dlo),float(dhi)];b['bounded_solver_coordinate']='delta/4; density in delta includes the exact 1/4 factor'
        for key in ['fit_eta_bounds','mc_conditional_intercept','mc_conditional_slopes','mc_conditional_variance','gaussian_mu','gaussian_cov','gaussian_parameters_identifiable','coords','evaluation_bounds','fit_truncation']:b.pop(key,None)
        b['schema']='bounded-marginal-conditional-gaussian-pair-v1'
    uv=(np.column_stack([solver_axis,x[:,2]])-np.asarray(b['bounded_center']))/np.asarray(b['bounded_scale']);design=np.column_stack([np.ones(len(x)),uv]);y=np.column_stack([x[:,0]*(1+x[:,3])if mass_chart=='detector'else x[:,0],np.log(x[:,3])])
    coef=np.linalg.solve((design*w[:,None]).T@design,(design*w[:,None]).T@y);residual=y-design@coef;cov=(residual*w[:,None]).T@residual
    np.linalg.cholesky(cov)
    b.update(conditional_mass_chart=mass_chart,bounded_mass_coordinate=bounded_mass_coordinate,joint_conditional_intercept=coef[0].tolist(),joint_conditional_slopes=coef[1:].tolist(),joint_conditional_cov=cov.tolist())
    return b

def fit_mixture(x,w,analysis_support,k=4,maxiter=12,seed=73,mass_chart='source',bounded_mass_coordinate='eta'):
    x,w=_training_data(x,w,analysis_support,mass_chart,bounded_mass_coordinate)
    if not isinstance(k,int)or k<1 or not isinstance(maxiter,int)or maxiter<1:raise ValueError('Positive integer component and iteration counts are required')
    w=np.asarray(w,float);w/=w.sum();chart=np.column_stack([x[:,0]*(1+x[:,3])if mass_chart=='detector'else x[:,0],np.sqrt(np.maximum(1-4*x[:,1],0))if bounded_mass_coordinate=='delta'else x[:,1],x[:,2],np.log(x[:,3])]);mean=w@chart;scale=np.sqrt(w@((chart-mean)**2));rng=np.random.default_rng(seed)
    if not np.isfinite(scale).all()or np.any(scale<=0):raise ValueError('Unresolved joint coordinate')
    sample=rng.choice(len(x),min(12000,len(x)),replace=True,p=w)
    cent,_=kmeans2((chart[sample]-mean)/scale,k,iter=20,minit='++',seed=seed)
    labels=vq((chart-mean)/scale,cent)[0];responsibility=np.eye(k)[labels];previous=-np.inf;history=[]
    for step in range(maxiter):
        cw=w[:,None]*responsibility;counts=cw.sum(0);component_ess=counts**2/np.sum(cw*cw,axis=0)
        if counts.min()<.001 or component_ess.min()<12:raise ValueError('Mixture component has insufficient weighted information')
        components=[fit_component(x,cw[:,j],analysis_support,mass_chart,bounded_mass_coordinate)for j in range(k)]
        logp=np.stack([component_logpdf(x,c)+np.log(p)for c,p in zip(components,counts)],axis=1);value=logsumexp(logp,axis=1);objective=float(w@value);history.append(objective)
        responsibility=np.exp(logp-value[:,None])
        if step>2 and abs(objective-previous)<2e-5:break
        previous=objective
    return dict(schema=SCHEMA if bounded_mass_coordinate=='delta'else ETA_SCHEMA,coordinates=['mc_source','eta','chi_eff','z'],density_chart=['mc_detector'if mass_chart=='detector'else'mc_source',bounded_mass_coordinate,'chi_eff','logz'],conditional_mass_chart=mass_chart,bounded_mass_coordinate=bounded_mass_coordinate,integration_reference_measure='dm1_source dm2_source dchi_eff dz'if bounded_mass_coordinate=='delta'else'dMc_source deta dchi_eff dz',
      fitted_density=('F_t=L*rho0*J_delta*z'if bounded_mass_coordinate=='delta'else'F_t=L*rho0*z')+('/(1+z)'if mass_chart=='detector'else'')+'; normalized in declared density_chart; quotient recovers scalar L',
      baseline_redshift_measure=dict(kind='source_time',H0=67.9,Om0=.3065,Tcmb0=0),rho_embedded_in_scalar_likelihood=False,
      components=components,component_weights=(counts/counts.sum()).tolist(),analysis_support=analysis_support,
      fit_method='Weighted EM of framework bounded '+bounded_mass_coordinate+'/chi quadratic marginals and joint conditional Gaussian mass/logz',
      em_iterations=step+1,em_objective_history=history,em_iteration_limit_reached=bool(step+1>=maxiter),component_row_ess=component_ess.tolist(),
      bounded_solver_max_error=float(max(c['quadrature_crosscheck_max_error']for c in components)),validation_status='candidate_unvalidated')


def fit_likelihood_mixture(x,w,analysis_support,*,input_measure,k=4,maxiter=12,seed=73,mass_chart='detector',bounded_mass_coordinate='delta'):
    """Fit a candidate from explicit flat-likelihood or common-baseline weights.

    x is Mc_source,eta,chi_eff,z. For likelihood_dx, w samples L dx, with all
    retained native priors already divided out. For common_baseline_dx, w samples
    L*rho0 dx. Original nonuniform posterior weights must have been retained in
    that deconvolution. The output always recovers scalar L by removing rho0.
    """
    x,w=_training_data(x,w,analysis_support,mass_chart,bounded_mass_coordinate)
    if input_measure not in ['likelihood_dx','common_baseline_dx']:
        raise ValueError('Declare likelihood_dx or common_baseline_dx; posterior weights are not likelihood weights')
    with np.errstate(divide='ignore'):
        logw=np.log(w)
    if input_measure=='likelihood_dx':logw+=np.log(rho0(x[:,3]))
    if bounded_mass_coordinate=='delta':logw+=log_mass_jacobian(x)
    weights=np.exp(logw-logsumexp(logw))
    model=fit_mixture(x,weights,analysis_support,k,maxiter,seed,mass_chart,bounded_mass_coordinate)
    model['input_measure']=input_measure
    model['acceptance_scope']='Experimental candidate only; no native-posterior, altered-prior, held-out or population recovery acceptance is implied.'
    return model
