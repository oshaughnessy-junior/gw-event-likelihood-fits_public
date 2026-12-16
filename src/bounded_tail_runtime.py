"""Compact nonnegative gates can only suppress the parent scalar likelihood."""
import numpy as np

SCHEMA='gw241011-bounded-tail-suppression-v1'


def chart(x):
    x=np.atleast_2d(np.asarray(x,float));z=x[:,3]
    return np.column_stack([x[:,0]*(1+z),np.sqrt(np.maximum(1-4*x[:,1],0)),x[:,2],np.log(z)])


def parent_formula(x,parent):
    """Continue the certified parent's formula within the new declared domain."""
    from native_spin_base_redshift import log_fitted,validate_model
    from native_posterior_redshift import distance_logfactor
    validate_model(parent);x=np.atleast_2d(x);mc=x[:,0]*(1+x[:,3]);jac=np.log(.5*mc*x[:,1]**-1.2)
    return log_fitted(x,parent)-jac-np.log(x[:,3])-distance_logfactor(x[:,3],parent['prior_contract'])


def falling_step(value,lo,hi):
    if not np.isfinite([lo,hi]).all() or not lo<hi:raise ValueError('Invalid compact gate interval')
    t=np.clip((np.asarray(value)-lo)/(hi-lo),0.,1.)
    return np.clip((1-t)**3*(1+3*t+6*t*t),0.,1.)


def gates(v,model):
    if not np.isfinite([model[k] for k in ['source_mc','source_width','delta_width','equal_delta_cut']]).all() or min(model[k] for k in ['source_mc','source_width','delta_width','equal_delta_cut'])<=0:raise ValueError('Invalid tail gate scales')
    v=np.atleast_2d(np.asarray(v,float));delta=v[:,1];chi=v[:,2];source=v[:,0]/(1+np.exp(v[:,3]))
    spin=(1-falling_step(chi,*model['spin_rise']))*falling_step(chi,*model['spin_fall'])
    source_gate=np.exp(-.5*((source-model['source_mc'])/model['source_width'])**2)
    low=source_gate*spin*np.exp(-.5*((delta-model['source_delta'])/model['delta_width'])**2)
    equal_low=source_gate*spin*np.exp(-.5*(delta/model['delta_width'])**2)
    return np.column_stack([falling_step(delta,0.,model['equal_delta_cut']),low,equal_low])


def log_likelihood_x(x,model,strict=True,raw=False):
    if model.get('schema')!=SCHEMA or model.get('rho_embedded_in_scalar_likelihood') is not False:raise ValueError('Unsupported bounded tail likelihood')
    coefficients=np.asarray(model['tail_coefficients'],float)
    if coefficients.shape!=(3,) or not np.isfinite(coefficients).all() or np.any(coefficients<0):raise ValueError('Tail corrections must only suppress likelihoods')
    x=np.asarray(x,float)
    if x.ndim<1 or x.shape[-1]!=4:raise ValueError('Expected source chirp mass, eta, effective spin and redshift')
    scalar=x.ndim==1;a=x.reshape(-1,4)
    with np.errstate(invalid='ignore',divide='ignore'):v=chart(a)
    fm=model['gate_model'];good=np.isfinite(a).all(axis=1)&(a[:,0]>0)&(a[:,1]>0)&(a[:,1]<=.25)&(a[:,3]>0)&((v>=fm['lower'])&(v<=fm['upper'])).all(axis=1)
    if strict and not good.all():raise ValueError('Unknown likelihood outside the declared evaluation domain; direct evaluation required')
    out=np.full(len(a),np.nan)
    if good.any():
        out[good]=parent_formula(a[good],model['parent_fit'])-gates(v[good],fm)@coefficients
        if raw:out[good]+=model['offset_ILE_minus_parent']
    return float(out[0]) if scalar else out.reshape(x.shape[:-1])
