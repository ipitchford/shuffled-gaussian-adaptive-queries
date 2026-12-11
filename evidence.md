# Evidence and scope

11 December 2026 · A guide to the primary comparisons

## The claim under examination

Chua et al., [Conjecture 3.2, p. 6](https://arxiv.org/pdf/2403.17673), proposed exact domination of adaptive shuffled queries by a particular Gaussian pair. The finite counterexamples are prior work. See [Mausberg, Appendix B](https://sammausberg.com/research/papers/adaptive_shuffled_gaussian_accounting.pdf) and [Shmalo](https://doi.org/10.5281/zenodo.24215419). Our question is whether the proposed pair understates the worst-case forward divergence by a nonvanishing fraction as the batch count grows.

Theorem 2.1 establishes the relative limit under its strict exponent condition. The main comparison holds uniformly over permitted policies and data, in the sense of an upper bound with matching examples. Individual policies need not incur that loss. In the reverse direction the matching example changes. The theorem does not settle whether identical ordinary records always suffice when the analyst can still adapt at finite T.

## Close precedents

| Source | Scope of the overlap |
|---|---|
| [Adaptive queries beat the conjectured worst case of shuffled DP-SGD, v1.0](https://doi.org/10.5281/zenodo.24451490), §6.1, Hypothesis 1 and Theorem 13 | Fixed-noise forward equivalence with identical ordinary records. Its hypothesis asks for finite equality of the operational optimum. The asymptotic result here cannot remove that condition from a finite accountant. |
| [Exact identical-record optimality for three shuffled Gaussian batches at high noise, v1.1](https://zenodo.org/records/24635305/files/paper.pdf?download=1), Theorem 4 | Uniform logarithmic estimates, also for growing noise. The revision number is important because the earlier text numbered this result differently. |
| [When shuffling attains the unamplified Gaussian privacy profile, v1.2](https://zenodo.org/records/24635067/files/paper.pdf?download=1), Theorems 4, A.2 and A.3 | Critical window at fixed counts, logarithmic rates and a slowly growing fresh-epoch range. |
| [Shvets, v2](https://doi.org/10.5281/zenodo.24088069) | Transpositions and the fixed-channel coefficient are prior work. The time ordering and projected adaptive remainder are essential to the argument in Section 7. |
| [Ditzhaus & Janssen](https://arxiv.org/pdf/1709.07264v2), Proposition 4.7, Remark 4.8 and Theorem 4.10 | The detection boundary, half variance, jump law and escape of likelihood mass have independent-contamination precedents. Sections 6 and 7 explain the transfer and the difference at the compulsory single-shift endpoint. |
| [Ertan & van Dijk, v3](https://arxiv.org/abs/2601.10237v3), Assumption 4.2, Theorem 6.1 and Corollary 6.2 | Their one-radius test gives a separation threshold. The comparison in Section 4 fixes ε and asks for a polynomially vanishing δ. It compares scales under the two requirements. |
| [Feldman & Shenfeld](https://arxiv.org/abs/2611.37850), §5, Appendix D and Appendix E.1 | Completing the square, discretising nonnegative sums and composing tests across passes are theirs. Our implementation at multiplier 2 uses one common coarsening and the likelihood ratio of its row distribution. See also their [multiscale convolution method](https://arxiv.org/abs/2610.42117). |

The search covered primary papers in proceedings, arXiv, Zenodo and author-hosted manuscripts accessible through web indexes. Searches included the conjecture number, heterogeneous queries, Gaussian shuffling, rare-event relative estimates, permutations, random allocation, sparse normal mixtures, likelihood-ratio limits and the exact benchmark values. The search did not establish historical priority. Posted versions may differ and recent or unindexed manuscripts may be missing. The authorship of anonymous preprints is undetermined.

## Source data and numerical assurance

**Tables 3 and 4, Figure 2.** These use no external data. checks/bracket.py, finite.py and refine.py compute them from the stated inequalities with outward rounding.

**Table 5.** The reference is [Mausberg, Table I, p. 5](https://sammausberg.com/research/papers/adaptive_shuffled_gaussian_accounting.pdf), [version record](https://doi.org/10.5281/zenodo.23244258). We use Pair L and Shuffle U for both noise multipliers. The much narrower interval for the binned maximum in §VI.B concerns that statistic alone. All twelve exchange bounds use the same inequality, Corollary 3.4. Its numerical implementation uses a wider lattice for the heavier tail. The strict lower tests concern a fixed pair. Our reported improvements compare against the displayed values and do not measure changes in a training algorithm's privacy.

**Table 7.** We used the [archived Gaussian single-pass results](https://github.com/moshenfeld/shuffling_amplification_via_random_allocation/blob/156c6cf31d8173d7d1b43bce6e1054a1065a6ac8/results/gaussian_single_pass.json), copied as checks/fsdata.json, with the authors' MIT notice in checks/fslicense.txt. The file is 71,505 bytes. The Git blob identifier is 0fd45435c232baaebc031dde95196c65a274b39e. Its SHA-256 digest is 6f30d96a8fc0b1898ba6fb22823f1b0766dbfddf5ab275c07120c837e8832ac8. The results repository revision differs from the underlying accounting library revision recorded inside the JSON. The comparison reads fig1.rows[*].shuffle_upper and the σ = 1 and σ = 2 entries of fig2.rows. These rows carry no adjacency field, but every value used coincides with an entry of shuffle_plds labelled zero_out for the same batch count and noise. The remaining thirteen Figure 2 points are outside the stated comparison, because the grid implementation used at T = 1,000 covers only σ = 1 and 2. We used neither the Poisson nor independent-allocation column.

**Independent cross-checks.** crosschecks/t2_check.py and crosschecks/bench_fft.py were written from the manuscript's statements without importing checks/. They are floating-point calculations and certify nothing; they confirm the two-batch counterexamples and show that the certified benchmark endpoints lie within 1% of an independent evaluation of Corollary 3.4.

We did not rerun the two comparator implementations. The calculations in this package apply to the printed settings. Optimising grid sizes, probabilities or split parameters elsewhere might change the ordering. The available verification does not certify floating-point implementations of training, the secrecy of permutations, or a particular final model. None of the finite endpoint calculations relies on Theorem 2.4.

