# Self-contained demo: same true changes, measured as beta and as M-values.
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score

from methylation import beta_values, m_values, moderated_t


def expit(x):
    return 1 / (1 + np.exp(-x))


def simulate(n_probes=12000, n_per_group=4, n_dmp=1200, seed=6):
    rng = np.random.default_rng(seed)
    comp = rng.choice(3, n_probes, p=[0.45, 0.15, 0.40])
    base = np.where(comp == 0, rng.beta(2, 30, n_probes), np.where(comp == 1, rng.beta(5, 5, n_probes), rng.beta(30, 3, n_probes)))
    logit = np.log(base / (1 - base))
    groups = np.array([False] * n_per_group + [True] * n_per_group)
    effect = np.zeros(n_probes)
    dmp = rng.choice(n_probes, n_dmp, replace=False)
    effect[dmp] = rng.choice([-1.0, 1.0], n_dmp)
    true_logit = logit[:, None] + np.outer(effect, groups) + rng.normal(0, 0.35, (n_probes, len(groups)))
    beta_true = expit(true_logit)
    total = rng.lognormal(9.0, 0.3, (n_probes, len(groups)))
    meth = np.clip(total * beta_true + rng.normal(0, 60, total.shape), 1, None)
    unmeth = np.clip(total * (1 - beta_true) + rng.normal(0, 60, total.shape), 1, None)
    is_dmp = np.zeros(n_probes, dtype=bool)
    is_dmp[dmp] = True
    return meth, unmeth, groups, base, is_dmp


def main():
    os.makedirs("figures", exist_ok=True)
    os.makedirs("results", exist_ok=True)
    meth, unmeth, groups, base, is_dmp = simulate()
    beta, mval = beta_values(meth, unmeth), m_values(meth, unmeth)
    t_beta, t_m = np.abs(moderated_t(beta, groups)), np.abs(moderated_t(mval, groups))

    strata = pd.cut(base, [0, 0.2, 0.8, 1.0], labels=["low (<0.2)", "middle", "high (>0.8)"])
    rows = []
    for s in strata.categories:
        m = np.asarray(strata == s)
        rows.append({"baseline_methylation": s, "probes": int(m.sum()), "true_dmps": int(is_dmp[m].sum()),
                     "auc_beta": round(roc_auc_score(is_dmp[m], t_beta[m]), 3),
                     "auc_m_value": round(roc_auc_score(is_dmp[m], t_m[m]), 3),
                     "median_abs_delta_beta_of_dmps": round(float(np.median(np.abs(
                         beta[m & is_dmp][:, groups].mean(1) - beta[m & is_dmp][:, ~groups].mean(1)))), 3)})
    rows.append({"baseline_methylation": "all probes", "probes": len(base), "true_dmps": int(is_dmp.sum()),
                 "auc_beta": round(roc_auc_score(is_dmp, t_beta), 3), "auc_m_value": round(roc_auc_score(is_dmp, t_m), 3),
                 "median_abs_delta_beta_of_dmps": None})
    table = pd.DataFrame(rows)
    table.to_csv("results/summary.csv", index=False)

    ctrl = ~groups
    null = ~is_dmp
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.8))
    for ax, vals, name in [(axes[0], beta, "beta"), (axes[1], mval, "M-value")]:
        ax.scatter(vals[null][:, ctrl].mean(1), vals[null][:, ctrl].std(1, ddof=1), s=2, alpha=0.2, color="#555555")
        ax.set_xlabel(f"mean {name}")
        ax.set_ylabel(f"SD of {name}")
    axes[0].set_title("Beta: variance squashed near 0 and 1")
    axes[1].set_title("M-value: roughly constant variance")
    x = np.arange(len(table))
    axes[2].bar(x - 0.2, table["auc_beta"], 0.4, label="test on beta", color="#c0504d")
    axes[2].bar(x + 0.2, table["auc_m_value"], 0.4, label="test on M-value", color="#2a7f62")
    axes[2].set_xticks(x, table["baseline_methylation"])
    axes[2].set_ylim(0.5, 1.0)
    axes[2].set_ylabel("AUC for finding true DMPs (moderated t)")
    axes[2].set_xlabel("baseline methylation of the probe")
    axes[2].set_title("Where the difference shows up")
    axes[2].legend()
    fig.tight_layout()
    fig.savefig("figures/demo.png", dpi=120)
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
