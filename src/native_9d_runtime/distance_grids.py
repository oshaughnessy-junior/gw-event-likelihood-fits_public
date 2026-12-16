"""Rebuild the exact analytic distance-prior grids for the native 9D extension."""
import re

import numpy as np
from astropy.cosmology import FlatLambdaCDM
from scipy.integrate import trapezoid
from scipy.interpolate import PchipInterpolator

from .native import number


def distance_grid(model):
    distance = model['bounds']['distance']
    lo, hi = distance['dl_min'], distance['dl_max']
    prior = model['prior_bound_proof']['analytic_prior_inventory']['luminosity_distance']
    if (prior != distance['proof'] or not 0 < lo < hi
            or (lo, hi) != (number(prior, 'minimum'), number(prior, 'maximum'))):
        raise ValueError('Native distance bounds do not match the analytic prior')
    dl = np.geomspace(lo, hi, 8193)
    kind = distance['kind']
    if (kind == 'luminosity_distance_squared'
            and re.match(r'(?:[\w.]+\.)?PowerLaw\(', prior) and number(prior, 'alpha') == 2):
        density = dl**2
    elif (kind in {'UniformSourceFrame', 'UniformComovingVolume'}
          and re.match(r'(?:[\w.]+\.)?' + kind + r'\(', prior)
          and re.search(r"""\bcosmology\s*=\s*['"]Planck15_LAL['"]""", prior)):
        cosmology = FlatLambdaCDM(H0=67.9, Om0=.3065, name='Planck15_LAL')
        z_grid = np.expm1(np.linspace(0, np.log1p(20), 100001))
        z = PchipInterpolator(cosmology.luminosity_distance(z_grid).value, z_grid)(dl)
        jacobian = dl/(1+z) + (1+z)*299792.458/cosmology.H(z).value
        density = cosmology.differential_comoving_volume(z).value/jacobian
        if kind == 'UniformSourceFrame':
            density /= 1+z
    else:
        raise ValueError('Unsupported analytic distance prior for grid reconstruction')
    density /= trapezoid(density, dl)
    return dict(dl=dl.tolist(), log_pdf_dl=np.log(density).tolist())
