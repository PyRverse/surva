"""A synthetic example; no network, R runtime, or downloaded dataset required."""

import numpy as np

from surva import sva

rng = np.random.default_rng(42)
n_features, n_samples = 600, 32
condition = np.repeat([0.0, 1.0], n_samples // 2)
model = np.column_stack((np.ones(n_samples), condition))
null_model = model[:, :1]
hidden = rng.normal(size=n_samples)
loadings = rng.normal(size=n_features)
loadings[::3] = 0
biological = rng.normal(size=n_features)
biological[::2] = 0
expression = (rng.normal(size=(n_features, n_samples))
              + np.outer(loadings, hidden) + np.outer(biological, condition))

fit = sva(expression, model, null_model, n_sv=1)
adjusted_model = np.column_stack((model, fit.sv))
print(f"Surrogate covariates: {fit.sv.shape}")
print(f"Design including condition and surrogate covariates: {adjusted_model.shape}")
print("Use this augmented design in a downstream model appropriate to the assay.")

