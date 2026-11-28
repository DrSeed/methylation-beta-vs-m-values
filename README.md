# Methylation: Beta vs M-values

> Beta values are for people. M-values are for statistics. Use both, for different jobs.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated methylation array intensities by `demo.py`: the mean-variance relationship on each scale, and how well each finds true differentially methylated probes (DMPs) at different baseline methylation levels.

## Why This Exists

A beta value (methylated / total signal) is easy to read: 0.8 means about 80% methylated. But it's bounded between 0 and 1, so probes near the edges have squashed variance and squashed changes. limma and similar tools borrow strength across probes by shrinking each probe's variance towards a common value, which assumes variance is roughly similar everywhere. M-values (log2 of methylated over unmethylated) stretch the edges back out. This repo simulates the same true changes and measures both scales.

## Which to Use When

| Task | Use | Why |
|------|-----|-----|
| Statistical testing (limma, t-tests, regression) | M-values | Roughly homoscedastic |
| Reporting effect sizes | Delta-beta | Biologically interpretable (for example "+12% methylation") |
| Plots and heatmaps for readers | Beta | Familiar 0-1 scale |
| Filtering tiny effects | Delta-beta threshold | An M-value difference can be big for a tiny beta change |

```python
from methylation import beta_values, m_values, welch_t
t = moderated_t(m_values(meth, unmeth), group_mask)
```

## When NOT to Use This

- **Raw intensities straight from IDATs.** Normalise first (for example noob, SWAN or functional normalisation).
- **Sequencing data (WGBS/RRBS).** You have counts, so model them directly (for example beta-binomial methods) instead.
- **Cell-type composition differences** between groups. Neither scale fixes confounding. Adjust for it.

## The Uncomfortable Truth

M-values find more hits at the extremes, and many of those hits are tiny in beta terms. Test on M, then filter on delta-beta, or you'll be publishing 1% methylation changes.

## Further Reading

- Du P. et al. "Comparison of Beta-value and M-value methods for quantifying methylation levels by microarray analysis." BMC Bioinformatics (2010).
- Bibikova M. et al. "High density DNA methylation array with single CpG site resolution." Genomics (2011).
- Aryee M. J. et al. "Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays." Bioinformatics (2014).
