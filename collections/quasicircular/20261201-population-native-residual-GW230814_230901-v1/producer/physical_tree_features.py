"""Expose physical source- and detector-mass features to the density correction."""

import numpy as np

FEATURES = ('log_mc_source', 'log_mc_detector')


def configure(module):
    original = module.features

    def features(x, model):
        result = original(x, model)
        if model.get('tree_mass_features') != list(FEATURES):
            return result
        source = np.log(x[:, 0])
        detector = source + np.log1p(x[:, 8])
        return np.column_stack((result, source, detector))

    module.features = features
