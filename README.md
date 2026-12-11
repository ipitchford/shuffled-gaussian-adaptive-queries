# Asymptotic worst cases and finite certificates for shuffled Gaussian mechanisms with adaptive queries

Preprint and reproducibility materials · 11 December 2026

DOI [10.5281/zenodo.25102316](https://doi.org/10.5281/zenodo.25102316) (all versions: [10.5281/zenodo.25102315](https://doi.org/10.5281/zenodo.25102315)).

## What this is about

Differentially private training often shuffles the data once per pass, cuts it into equal batches and adds Gaussian noise to each batch sum. The training procedure may choose each query after seeing earlier noisy outputs. Chua et al. proposed one simple pair of Gaussian mixtures as the worst case for this setting. Mausberg, Shmalo and an anonymous preprint showed that adaptive queries can beat that pair at every finite number of batches. This paper asks how large the shortfall can be.

The answer has two parts. Asymptotically, the pair is worst to first order in the forward direction: Theorem 2.1 shows that the true worst-case divergence and the pair's divergence differ by a factor tending to one. At practical sizes that factor can still be large, so the paper also gives certified finite brackets (Section 5, Table 3, Figure 2) and certified benchmark intervals (Section 9, Table 5).

## Where to start

- **shuffled-gaussian-privacy.pdf** is the paper. The abstract and the "In plain terms" box summarise it. Table 1 lists every claim with its status and how it was checked, and Table 2 collects the notation.
- Theorem 2.1 is the asymptotic result. Corollary 3.4 is the finite inequality behind every upper bound. Proposition 5.1 with Table 3 and Figure 2 gives the certified brackets. Table 5 compares certified bounds with the twelve published benchmark settings of Mausberg. Table 7 compares with archived calculations of Feldman and Shenfeld. Section 11 states the limits and open problems.
- **privacy-decisions.pdf** is a one-page supplementary guide to two benchmark decisions at noise multiplier 2.
- **evidence.md** describes the sources, the closest prior work and the scope of each comparison.
- **REVIEW.md** records the internal review: what was checked, what was found and what changed.

## Scope

The results concern the whole sequence of noisy releases. Each pass shuffles all records uniformly and secretly into equal batches. Every response has Euclidean norm at most one, and the noise is fresh independent Gaussian noise. The policy sees only the released transcript and its own independent coins. The benchmarks use fresh permutations and zero-out adjacency, in which one record keeps its place and contributes zero. Releasing only a final model can cost less. No particular training implementation or data set was audited.

## Replay the certified checks

The tested machine was Apple silicon running macOS, with CPython 3.12.11, GNU MPFR and GMP from Homebrew (loaded through ctypes) and mpmath 1.3.0. mpmath is used by checks/precision.py, for its 100-digit re-evaluation, and by checks/bracket.py, for its optional parameter search. Everything else uses the Python standard library. From this directory:

    shasum -a 256 -c SHA256SUMS
    env OMP_NUM_THREADS=1 DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib \
      uv run --no-project --python 3.12 --with mpmath==1.3.0 python3 -B verify.py

On Linux, `sha256sum -c SHA256SUMS` and `python3 -B verify.py` with libmpfr and libgmp installed are equivalent. DYLD_FALLBACK_LIBRARY_PATH is needed only on macOS, so that ctypes can find the Homebrew libraries.

verify.py first runs `build_tables.py --test`. This checks that benchmarks.csv and one-pass-comparison.csv agree with the logs. It then runs the sixteen scripts in checks/ one at a time and compares each script's standard output byte for byte with its stored log. replay.txt is the output of the replay recorded for this release. It took 2 minutes 24 seconds in total; the longest single script, stability.py, took 51 seconds. Peak memory was about 1.6 GB, in binned_max.py. The checks use no network access, random draws or private data. Keep Python assertions enabled: verify.py refuses to run with them disabled. Other library versions can change the last digits of diagnostic floating-point calculations. A mismatch should be investigated before relying on a replay.

## What each script establishes

| File in checks/ | Role |
|---|---|
| exchange.py | Exact rational enumeration of the exchange identity (Lemma 3.2) and the projected-score identities of Section 7 for T = 2 to 5, with negative controls for reused permutations. These are algebra tests only. |
| finite.py | Table 4 and eq. (finite2): maximum-test lower bounds and common sufficient noise levels at one pass, in directed arithmetic. Also provides the interval library used by the other scripts. |
| refine.py | Appendix B: the sharper zero-out one-pass bound, used in Table 4 and by bracket.py and calibrate.py. |
| bracket.py | Section 5, Table 3 and Figure 2: certified lower and upper brackets for Theorem 2.1 at one pass, ε = 1, σ ∈ {1, 2}, T = 10² to 10¹². `python3 bracket.py --search` reruns the floating-point parameter search (about 15 minutes). |
| design.py | Section 8: the design formula and the leading-term root compared with the certified brackets. A diagnostic, not a certificate. |
| sampling.py | Section 8: Poisson-sampling upper bounds against shuffled lower bounds at matched expected use. |
| full_grid.py | Section 9 and Appendix A: both directional upper bounds for all twelve rows of Table 5, plus the two one-pass grid values of Table 7 at δ = 10⁻⁶. |
| epochs.py | Earlier, slightly looser certificates at noise multiplier 2, kept as a regression test and quoted in Section 9. |
| gridtest.py | Multiscale addition against direct integer convolution on 80 inputs and 57,826 hinge inequalities, including forced truncations. |
| stability.py | The three improved σ = 1 upper bounds repeated at twice the entry resolution. |
| top_two.py | Section 9: lower test from the two largest observations at noise multiplier 1. |
| scores.py | Section 9: completed-square row test at noise multiplier 2, adapted from Feldman and Shenfeld, with exact integer polynomial multiplication. |
| binned_max.py | Section 9: the per-pass maximum statistic of Mausberg, recomputed in the same arithmetic so that lower-bound gains are like for like. Peak memory about 1.6 GB. |
| inversions.py | Table 6: double-precision inversions of the two asymptotic formulas and regime diagnostics. Diagnostic only. |
| calibrate.py | Table 7: verifies the archived data, the two directional scalar bounds and the Gaussian caps. |
| precision.py | Re-evaluates the 24 directional expressions of the one-pass comparison with mpmath at 100 decimal places. |

## Independent cross-checks

The two scripts in crosschecks/ were written from the paper's statements without importing anything from checks/. They are floating-point calculations and certify nothing.

| File in crosschecks/ | Role | Time |
|---|---|---|
| t2_check.py | The two-batch problem (T = 2) by numerical quadrature: the reference pair, a switching adaptive policy, the adaptive rule family of the anonymous preprint's Theorem 23, and the right side of Corollary 3.4. | 49 s |
| bench_fft.py | Corollary 3.4 at T = 1,000, σ = 2, evaluated by floating-point convolution (run as `bench_fft.py 2`). It prints its own elapsed times, so those figures vary between runs. | 10 s |

They were run with numpy 2.5.5, scipy 1.18.1 and mpmath 1.3.0:

    cd crosschecks
    env OMP_NUM_THREADS=1 uv run --no-project --python 3.12 --with numpy==2.5.5 \
      --with scipy==1.18.1 --with mpmath==1.3.0 python3 -B t2_check.py
    env OMP_NUM_THREADS=1 uv run --no-project --python 3.12 --with numpy==2.5.5 \
      --with scipy==1.18.1 --with mpmath==1.3.0 python3 -B bench_fft.py 2

## Data files

- **mausberg-table-I.csv** holds 24 endpoints transcribed from Mausberg (2026), Table I. They were not recomputed.
- **benchmarks.csv** gives our certified endpoints next to the transcribed values (Table 5). combined_upper is the smaller of the two upper endpoints. Each lower endpoint is excluded and each upper endpoint is included.
- **one-pass-comparison.csv** gives Table 7. It compares the archived floating-point values of Feldman and Shenfeld with our scalar bound, our grid bound where available, and the Gaussian cap.
- **checks/inversions.txt** holds the diagnostics of Table 6. Its last column, (U − L)/U, is rounded up.
- **checks/fsdata.json** contains the archived results of Feldman and Shenfeld, unchanged. **checks/fslicense.txt** is their MIT licence notice, which must accompany the data.

## Rebuild the documents

- **Paper:** run pdfLaTeX three times on shuffled-gaussian-privacy.tex. The bibliography is embedded, so BibTeX is not needed. The figures fig-brackets.pdf and fig-regimes.pdf must be in the same directory.
- **Figures:** `uv run --no-project --python 3.12 --with matplotlib==3.10.0 python3 -B make_figures.py`. This reads checks/bracket.txt and checks/inversions.txt.
- **Guide:** `uv run --no-project --python 3.12 --with reportlab==4.4.9 --with matplotlib==3.10.0 python3 -B make_brief.py`. It uses DejaVu fonts from /usr/share/fonts/truetype/dejavu/ or, failing that, the copy bundled with matplotlib.
- **Tables:** `python3 build_tables.py` regenerates the two comparison CSV files from the logs, and `python3 build_tables.py --test` checks them without writing.

File metadata can differ between builds.

## Assurance, authorship and licence

The paper reports hand-written analytic proofs and deterministic numerical certificates. The certificates use outward-rounded interval arithmetic for inequalities proved in the paper. No proof is formalised in a proof assistant. An AI system developed the text and code. Separate AI instances, including one from a different model family, audited each main argument and the numbers. Defects they found were repaired, and the repaired arguments were audited again (REVIEW.md). This is an internal check. The paper has not been peer reviewed.

Author: Anonymous. The text, figures and data produced here are released under CC0-1.0, and the original code under the MIT licence. Third-party material keeps its own licence (LICENSE.md).
