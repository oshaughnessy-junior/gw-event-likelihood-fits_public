"""Cartesian spin charts and a smooth likelihood with a separate native prior.

The input measure is dMc_source dq d^3s1 d^3s2 dz. The distance prior is
supplied as log(dP/dz) under the reference's coordinate cosmology.
"""

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import expit, logsumexp

SPIN_CHARTS = ('cartesian', 'weighted_cartesian')
MASS_FRAMES = ('source', 'detector')
NONSPIN = (0, 1, 8)


def pn_aligned_transform(points):
    """Leading detector-frame spin-orbit phase at fixed nonspinning coordinates."""
    mass, q, z = points[:, NONSPIN].T
    eta = q/(1+q)**2
    b1 = (113/12 + 25*q/4)/(1+q)**2
    b2 = (q**2*113/12 + 25*q/4)/(1+q)**2
    shift = 4*np.pi/np.hypot(b1, b2)
    log_scale = -2/3*np.log(mass*(1+z)/10) - 3/5*np.log(eta/.25)
    return b2/b1, shift, log_scale


def spin_log_jacobian(points, spin_chart):
    if spin_chart == 'pn_phase':
        return pn_aligned_transform(points)[2]
    return np.zeros(len(points))


def _spin_rotation(points, spin_chart, inverse=False):
    if spin_chart == 'cartesian':
        return points[:, 2:8].copy()
    q = points[:, 1]
    weight = np.column_stack((q**2, q**2, q))
    spins = points[:, 2:8].copy()
    if spin_chart == 'pn_phase':
        weight[:, 2], shift, log_scale = pn_aligned_transform(points)
        if inverse:
            spins[:, 2] = spins[:, 2]*np.exp(-log_scale) + shift
    elif spin_chart != 'weighted_cartesian':
        raise ValueError('Unknown spin chart')
    if inverse:
        weight = -weight
    scale = np.sqrt(1 + weight**2)
    first, second = spins[:, :3], spins[:, 3:]
    rotated = np.column_stack(((first + weight * second) / scale,
                               (second - weight * first) / scale))
    if spin_chart == 'pn_phase' and not inverse:
        rotated[:, 2] = (rotated[:, 2] - shift)*np.exp(log_scale)
    return rotated


def coordinates(points, spin_chart, mass_frame, *, inverse=False):
    """Map physical points to or from an invertible, signed Cartesian chart."""
    if mass_frame not in MASS_FRAMES:
        raise ValueError('Unknown mass frame')
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 9:
        raise ValueError('Expected an N by 9 coordinate array')
    output = points.copy()
    if inverse:
        output[:, 8] = np.expm1(points[:, 8])
        output[:, 1] = np.exp(points[:, 1])
        mass_log = points[:, 0] - points[:, 8] if mass_frame == 'detector' else points[:, 0]
        output[:, 0] = np.exp(mass_log)
        output[:, 2:8] = _spin_rotation(output, spin_chart, inverse=True)
    else:
        output[:, 2:8] = _spin_rotation(points, spin_chart)
        output[:, 8] = np.log1p(points[:, 8])
        output[:, 1] = np.log(points[:, 1])
        output[:, 0] = np.log(points[:, 0])
        if mass_frame == 'detector':
            output[:, 0] += output[:, 8]
    return output


def physical_support(points, bounds):
    mc_source, q, z = points[:, NONSPIN].T
    mc = mc_source * (1 + z)
    with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
        m1 = mc * (1 + q)**.2 / q**.6
        m2 = m1 * q
        radii2 = np.column_stack((np.sum(points[:, 2:5]**2, axis=1),
                                  np.sum(points[:, 5:8]**2, axis=1)))
    good = (np.isfinite(points).all(axis=1) & (mc_source > 0) & (q > 0)
            & (q <= 1) & (z >= 0) & np.all(radii2 <= np.asarray(bounds['spin_caps'])**2, axis=1))
    for values, key in ((q, 'q'), (z, 'z'), (mc, 'mc_det'), (m1, 'm1_det'),
                        (m2, 'm2_det'), (m1 + m2, 'mtotal_det')):
        low, high = bounds.get(key + '_min'), bounds.get(key + '_max')
        if low is not None:
            good &= values >= low
        if high is not None:
            good &= values <= high
    return good


def log_gaussian_mixture(points, density, indexes=None):
    """Log density of the mixture or its marginal in the selected columns."""
    indexes = tuple(range(len(density['means'][0]))) if indexes is None else indexes
    values = points[:, indexes]
    terms = []
    for weight, mean, covariance in zip(density['weights'], density['means'], density['covariances']):
        factor = np.linalg.cholesky(np.asarray(covariance)[np.ix_(indexes, indexes)])
        delta = values - np.asarray(mean)[list(indexes)]
        standardized = solve_triangular(factor, delta.T, lower=True)
        norm = .5 * len(indexes) * np.log(2 * np.pi) + np.log(np.diag(factor)).sum()
        terms.append(np.log(weight) - norm - .5 * np.sum(standardized**2, axis=0))
    return logsumexp(terms, axis=0)


def smooth_features(chart, correction, model):
    """Evaluate the fixed linear, quadratic and Fourier feature basis."""
    scaled = (chart - np.asarray(correction['center'])) / np.asarray(correction['scale'])
    # Smoothly suppress extreme chart leverage in extrapolation.
    scaled = 4 * np.tanh(scaled / 4)
    first, second = np.triu_indices(scaled.shape[1])
    phase = scaled @ np.asarray(correction['frequencies']).T + correction['phases']
    columns = [scaled, scaled[:, first] * scaled[:, second], np.cos(phase)]
    if correction.get('radial_features'):
        physical = coordinates(chart, model['spin_chart'], model['mass_frame'], inverse=True)
        squared = np.column_stack((np.sum(physical[:, 2:5]**2, axis=1),
                                   np.sum(physical[:, 5:8]**2, axis=1)))
        radii2 = squared / np.asarray(model['bounds']['spin_caps'])**2
        primary, secondary = (4*np.tanh(radii2/2) - 1).T
        columns.extend((primary, secondary, primary**2, secondary**2, primary*secondary,
                        primary**2*secondary, primary*secondary**2, primary**2*secondary**2,
                        primary[:, None]*scaled[:, NONSPIN], secondary[:, None]*scaled[:, NONSPIN]))
    return np.column_stack(columns)


def physical_cdf_axes(x):
    """Physical masses, spins, redshift and smooth squared precession."""
    mass, q, z = x[:, NONSPIN].T
    first = np.square(x[:,2:4]).sum(axis=1)
    ratio = q*(4*q+3)/(4+3*q)
    second = ratio**2 * np.square(x[:,5:7]).sum(axis=1)
    soften = .012
    precession2 = soften*(np.logaddexp(first/soften, second/soften)-np.log(2))
    return np.column_stack((np.log(mass*(1+z)),q,x[:,2:8],np.log1p(z),precession2))


def physical_conditional_axes(x):
    """Mass and spin summaries expressed smoothly at zero spin."""
    mass, q, z = x[:, NONSPIN].T
    precession = physical_cdf_axes(x)[:, 9]
    aligned = (x[:,4]+q*x[:,7])/(1+q)
    a2_squared = np.square(x[:,5:8]).sum(axis=1)
    return np.column_stack((np.log(mass), precession, aligned, a2_squared))


def physical_local_axes(x):
    """Use signed-spin smooth functions to resolve the conditional checks."""
    mass, q, z = x[:, NONSPIN].T
    primary = mass*(1+q)**.2/q**.6
    transverse2 = np.square(x[:,2:4]).sum(axis=1)
    precession2 = physical_cdf_axes(x)[:,9]
    return np.column_stack((np.log(mass),np.log(mass*(1+z)),np.log(primary),q,np.log1p(z),
                            transverse2,precession2))


def transverse_features(chart, model, correction):
    """Smooth CDF and conditional features in squared primary in-plane spin."""
    x = coordinates(chart, model['spin_chart'], model['mass_frame'], inverse=True)
    radius2 = np.square(x[:, 2:4]).sum(axis=1)
    mass, q, redshift = x[:, NONSPIN].T
    primary = mass * (1+q)**.2 / q**.6
    conditions = np.column_stack((np.log(primary), q, np.log1p(redshift)))
    scaled = (conditions - correction['center']) / correction['scale']
    knots = correction.get('condition_knots')
    if knots is None:
        local = expit((scaled[:, :, None] - np.array([-1., 0., 1.])) / .45).reshape(len(x), -1) - .5
    else:
        edges = expit((np.asarray(knots) - scaled[:, :, None]) / correction.get('condition_bandwidth', .14))
        edges = np.concatenate((np.zeros((*scaled.shape, 1)), edges, np.ones((*scaled.shape, 1))), axis=2)
        local = np.diff(edges, axis=2).reshape(len(x), -1)
    pivots = np.asarray(correction['pivots'])
    smooth_cdf = expit((pivots**2 - radius2[:, None]) / (2*pivots*correction['bandwidth']))
    interactions = (smooth_cdf[:, :, None] * local[:, None, :]).reshape(len(x), -1)
    features = [smooth_cdf, interactions]
    if knots is not None:
        features.append(local)
    if 'aligned_spin_knots' in correction:
        aligned = (x[:, 4]+q*x[:, 7])/(1+q)
        aligned_cdf = expit((np.asarray(correction['aligned_spin_knots'])-aligned[:, None])
                           / correction['aligned_spin_bandwidth'])
        features.extend((aligned_cdf,
                         (aligned_cdf[:, :, None]*local[:, None, :]).reshape(len(x), -1),
                         expit((np.asarray(correction['q_knots'])-q[:, None])/correction['q_bandwidth'])))
    if 'primary_spin2_knots' in correction:
        a1_sq = np.square(x[:,2:5]).sum(axis=1)
        a2_sq = np.square(x[:,5:8]).sum(axis=1)
        gates = expit((np.asarray(correction['primary_spin2_knots']) - a1_sq[:,None]) / correction.get('primary_spin2_gate_bandwidth', .035))
        gates = np.diff(np.column_stack((np.zeros(len(x)),gates,np.ones(len(x)))),axis=1)
        secondary_cdf = expit((pivots**2-a2_sq[:,None])/(2*pivots*.035))
        spin_pair = (gates[:,:,None]*secondary_cdf[:,None,:]).reshape(len(x),-1)
        features.extend((spin_pair,gates))
    if 'mass_redshift_knots' in correction:
        extra = np.column_stack((np.log(mass*(1+redshift)), np.log1p(redshift)))
        centers = np.asarray(correction['mass_redshift_knots'])
        bands = np.asarray(correction['mass_redshift_bandwidths'])
        cdf = expit((centers-extra[:, :, None])/bands[:, None])
        features.append(cdf.reshape(len(x), -1))
        # Include detector-frame chirp mass and redshift joint structure.
        features.append((cdf[:, 0, ::2, None]*cdf[:, 1, None, ::2]).reshape(len(x), -1))
    if 'primary_magnitude_knots' in correction:
        primary_sq = np.square(x[:,2:5]).sum(axis=1)
        primary_cdf = expit((np.asarray(correction['primary_magnitude_knots'])-primary_sq[:,None])
                           /correction['primary_magnitude_bandwidth'])
        features.append(primary_cdf)
    if 'primary_transverse_tail_pivots' in correction:
        tail_pivots = np.asarray(correction['primary_transverse_tail_pivots'])
        width = correction['primary_transverse_tail_bandwidth']
        tail_cdf = expit((tail_pivots**2-radius2[:,None])/(2*tail_pivots*width))
        features.append(tail_cdf)
    if 'joint_cdf_knots' in correction:
        axes = physical_cdf_axes(x)
        knots = np.asarray(correction['joint_cdf_knots'])
        bands = np.asarray(correction['joint_cdf_bandwidth'])
        cdf = expit((knots-axes[:, :, None])/bands[:, None])
        features.append(cdf.reshape(len(x), -1))
        left, right = np.triu_indices(9, k=1)
        body = cdf[:, :, [1, 3]]
        features.append((body[:, left, :, None] * body[:, right, None, :]).reshape(len(x), -1))
        features.append((body[:, [0,1,8], :, None] * body[:, 9, None, None, :]).reshape(len(x), -1))
    if 'physical_conditional_knots' in correction:
        special = physical_conditional_axes(x)
        knots = np.asarray(correction['physical_conditional_knots'])
        bands = np.asarray(correction['physical_conditional_bandwidth'])
        special_cdf = expit((knots-special[:, :, None])/bands[:, None])
        features.append(special_cdf.reshape(len(x), -1))
        # Calibrate precession with q and redshift and aligned spin with both masses and redshift.
        responses = special_cdf[:, [0, 1, 1, 2, 2, 2], :]
        conditioning = cdf[:, correction['conditional_axes_order'], :]
        features.append((responses[:, :, :, None]*conditioning[:, :, None, :]).reshape(len(x), -1))
        features.append((special_cdf[:, 3, :, None]*gates[:, None, :]).reshape(len(x), -1))
    if 'local_redshift_knots' in correction:
        redshift_edges = expit((np.asarray(correction['local_redshift_knots'])-np.log1p(redshift)[:,None])
                               / correction['local_redshift_bandwidth'])
        redshift_gates = np.diff(np.column_stack((np.zeros(len(x)),redshift_edges,np.ones(len(x)))),axis=1)
        dependent = np.column_stack((smooth_cdf,special_cdf[:,1,:],special_cdf[:,2,:]))
        features.append((dependent[:,:,None]*redshift_gates[:,None,:]).reshape(len(x),-1))
    if 'massspin_gate_knots' in correction:
        local_x = physical_local_axes(x)
        gate_edges = expit((np.asarray(correction['massspin_gate_knots'])-local_x[:,:5,None])
                           / np.asarray(correction['massspin_gate_bandwidth'])[:,None])
        edges = np.concatenate((np.zeros((*local_x[:,:5].shape,1)),gate_edges,
                                np.ones((*local_x[:,:5].shape,1))),axis=2)
        gates_by_axis = np.diff(edges,axis=2)
        responses = expit((np.asarray(correction['massspin_response_knots'])-local_x[:,:,None])
                          / np.asarray(correction['massspin_response_bandwidth'])[:,None])
        for conditioning, response in ((0,4),(1,4),(2,5),(3,5),(4,5),(3,6),(4,6)):
            interaction = responses[:,response,:,None]*gates_by_axis[:,conditioning,None,:]
            features.append(interaction.reshape(len(x),-1))
    if 'precession_redshift_pivots' in correction:
        cuts = np.asarray(correction['precession_redshift_cutoffs'])
        edges = expit((cuts-np.log1p(redshift)[:,None])/correction['precession_redshift_width'])
        central_redshift = edges[:,1]-edges[:,0]
        scale = q*(4*q+3)/(4+3*q)
        second_sq = scale**2*np.square(x[:,5:7]).sum(axis=1)
        radii = np.asarray(correction['precession_redshift_pivots'])
        width = 2*radii*correction['precession_radius_width']
        first_cdf = expit((radii**2-radius2[:,None])/width)
        second_cdf = expit((radii**2-second_sq[:,None])/width)
        features.append(first_cdf*second_cdf*central_redshift[:,None])
    return np.column_stack(features)


def log_tilt(chart, model):
    correction = model.get('correction')
    log_factor = np.zeros(len(chart))
    if correction is not None:
        log_factor += smooth_features(chart, correction, model) @ np.asarray(correction['coefficients'])
    transverse = model.get('transverse_calibration')
    if transverse is not None:
        linear = transverse_features(chart, model, transverse) @ np.asarray(transverse['coefficients'])
        if 'log_factor_limit' in transverse:
            limit = transverse['log_factor_limit']
            if not 0 < limit < np.inf:
                raise ValueError('Invalid bound on the log calibration factor')
            linear = limit*np.tanh(linear/limit)
        log_factor += linear
    return log_factor


def log_likelihood(points, model, log_distance_prior_z):
    """Evaluate the scalar likelihood up to a constant on its declared prior domain."""
    points = np.asarray(points, dtype=float)
    usable = physical_support(points, model['bounds'])
    output = np.full(len(points), -np.inf)
    if usable.any():
        selected = points[usable]
        mc_source, q, z = selected[:, NONSPIN].T
        chart = coordinates(selected, model['spin_chart'], model['mass_frame'])
        # The component-mass prior is uniform in detector-frame masses.
        # Spin-volume weights used in fitting have removed the two a^-2 factors.
        log_mass_jacobian = np.log(mc_source) - 1.2*np.log(q) + .4*np.log1p(q) + 2*np.log1p(z)
        log_chart_jacobian = -np.log(mc_source) - np.log(q) - np.log1p(z)
        log_chart_jacobian += spin_log_jacobian(selected, model['spin_chart'])
        output[usable] = (log_gaussian_mixture(chart, model['density']) + log_tilt(chart, model)
                          + log_chart_jacobian
                          - log_mass_jacobian - log_distance_prior_z(z))
    return output
