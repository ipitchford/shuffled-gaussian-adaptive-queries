# AI index

Machine-oriented map of this package. Every path below is relative to this file.

## Subject

The paper studies differentially private training with shuffled equal-size batches, Gaussian noise and adaptively chosen queries. Chua et al. proposed one Gaussian mixture pair as the worst case. This package shows that the pair attains the worst forward divergence to first order (Theorem 2.1, a factor 1 + o(1)) under a strict pass-exponent condition. It certifies finite brackets on that factor (Proposition 5.1) and certified benchmark intervals. Status: AI-assisted, internally checked and not peer reviewed. The proofs are hand-written and not formalised in a proof assistant.

## Claims and where they are checked

| Claim | Paper location | Evidence |
|---|---|---|
| Finite comparison inequality (label exchange, convex order) | Lemmas 3.1-3.3, Corollary 3.4 | [checks/exchange.py](checks/exchange.py), [crosschecks/t2_check.py](crosschecks/t2_check.py) |
| Relative asymptotic for the forward worst case | Theorem 2.1, Section 4 | proof only; finite brackets below |
| Certified one-pass brackets, T = 10^2 to 10^12 | Proposition 5.1, Table 3, Figure 2 | [checks/bracket.py](checks/bracket.py), [checks/bracket.txt](checks/bracket.txt) |
| Many-pass transition at vanishing noise (limits known for independent contamination) | Theorem 2.3, Section 6 | proof only |
| Fixed-noise limit and moderate deviations | Theorem 2.4, Section 7 | proof only (projection identity in [checks/exchange.py](checks/exchange.py)) |
| One-pass sufficient noise levels | Table 4 | [checks/finite.txt](checks/finite.txt), [checks/refine.txt](checks/refine.txt) |
| Twelve benchmark intervals against Mausberg (2026), Table I | Table 5 | [benchmarks.csv](benchmarks.csv), [checks/full_grid.txt](checks/full_grid.txt), [checks/binned_max.txt](checks/binned_max.txt), [checks/scores.txt](checks/scores.txt), [checks/top_two.txt](checks/top_two.txt) |
| Asymptotic formulas fall outside certified intervals | Table 6 | [checks/inversions.txt](checks/inversions.txt) |
| Comparison with archived Feldman-Shenfeld values | Table 7 | [one-pass-comparison.csv](one-pass-comparison.csv), [checks/calibrate.txt](checks/calibrate.txt) |

## Files

- Paper: [shuffled-gaussian-privacy.pdf](shuffled-gaussian-privacy.pdf), source [shuffled-gaussian-privacy.tex](shuffled-gaussian-privacy.tex), figures [fig-brackets.pdf](fig-brackets.pdf) and [fig-regimes.pdf](fig-regimes.pdf).
- One-page guide: [privacy-decisions.pdf](privacy-decisions.pdf).
- Guide to the package and replay instructions: [README.md](README.md). Sources and scope: [evidence.md](evidence.md). Internal review record: [REVIEW.md](REVIEW.md). Licences: [LICENSE.md](LICENSE.md).
- Replay runner [verify.py](verify.py) and its recorded output [replay.txt](replay.txt). The table builder is [build_tables.py](build_tables.py).
- Certified checks: [checks/](checks/). Independent floating-point cross-checks: [crosschecks/](crosschecks/).
- Hashes: [SHA256SUMS](SHA256SUMS).
- Release records: DOI 10.5281/zenodo.25102316 (all versions 10.5281/zenodo.25102315); citation metadata [CITATION.cff](CITATION.cff); deposit metadata [.zenodo.json](.zenodo.json); prior-art, limitation and extension records [RESEARCH_GATES.json](RESEARCH_GATES.json); release replay [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment [ENVIRONMENT.txt](ENVIRONMENT.txt); CI workflow [.github/workflows/verify.yml](.github/workflows/verify.yml).

## Reading rules

- Upper endpoints are certified by outward-rounded arithmetic for inequalities proved by hand. Lower endpoints come from explicit tests on a fixed-query example and do not measure the gain from adaptation.
- The Mausberg and Feldman-Shenfeld values are transcribed or archived, and were not rerun.
- Asymptotic formulas (Table 6) are diagnostics and must not be used to calibrate a deployment.
