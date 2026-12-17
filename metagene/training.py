"""Training-only feature statistics for SL models."""
from dataclasses import dataclass
import numpy as np


def _moments(values):
    valid = np.isfinite(values)
    count = valid.sum(axis=0)
    clean = np.where(valid, values, 0)
    mean = clean.sum(axis=0) / np.maximum(count, 1)
    variance = np.where(valid, (values - mean) ** 2, 0).sum(axis=0) / np.maximum(count, 1)
    std = np.sqrt(variance)
    std = np.where(std > 1e-8, std, 1.0)
    return mean.astype(np.float32), std.astype(np.float32), count


@dataclass
class FeatureNormalizer:
    mean: np.ndarray
    std: np.ndarray
    active: np.ndarray

    @classmethod
    def fit(cls, values, indices):
        selected = np.asarray(values)[indices]
        mean, std, _ = _moments(selected)
        supported = np.isfinite(selected).any(axis=0)
        active = np.zeros_like(supported)
        active[supported] = np.nanstd(selected[:, supported], axis=0) > 1e-8
        return cls(mean, std, active)

    def transform(self, values):
        standardized = (np.asarray(values) - self.mean) / self.std
        # Only coordinates supported by training variation have learned weights.
        standardized[:, ~self.active] = 0
        return np.where(np.isfinite(standardized), standardized, 0).astype(np.float32)
