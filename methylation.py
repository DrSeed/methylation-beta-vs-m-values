# DNA methylation array values: beta and M-values, conversions, and a per-probe t-statistic.
import numpy as np


def beta_values(meth, unmeth, offset=100.0):
    return meth / (meth + unmeth + offset)


def m_values(meth, unmeth, alpha=1.0):
    return np.log2((meth + alpha) / (unmeth + alpha))


def beta_to_m(beta):
    beta = np.clip(beta, 1e-6, 1 - 1e-6)
    return np.log2(beta / (1 - beta))


def m_to_beta(m):
    return 2 ** m / (2 ** m + 1)


def moderated_t(values, groups, d0=4.0):
    """limma-style moderated t: each probe's variance is shrunk towards the median variance
    of all probes. values: (probes, samples); groups: boolean mask of group B."""
    a, b = values[:, ~groups], values[:, groups]
    na, nb = a.shape[1], b.shape[1]
    d = na + nb - 2
    s2 = ((na - 1) * a.var(axis=1, ddof=1) + (nb - 1) * b.var(axis=1, ddof=1)) / d
    s2_post = (d0 * np.median(s2) + d * s2) / (d0 + d)
    return (b.mean(axis=1) - a.mean(axis=1)) / np.sqrt(s2_post * (1 / na + 1 / nb))
