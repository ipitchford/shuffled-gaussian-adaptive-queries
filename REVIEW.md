# Internal review record

This record covers the internal review of the manuscript, which was circulated in draft as "Sharp privacy limits for adaptive Gaussian training with shuffled batches" and is released here as "Asymptotic worst cases and finite certificates for shuffled Gaussian mechanisms with adaptive queries". Every reviewer was an AI system. This is an internal check, not peer review.

## What was done

1. **Simulated journal review of the draft.** Five AI reviewers worked independently: an editor and reviewers for methodology, the privacy and probability literature, cross-disciplinary relevance, and the strongest counter-arguments. Their reports were combined into one decision, which asked for a major revision with ten required items, sixteen suggested items and eight optional items.
2. **Independent code by the review lead,** written from the statements rather than from the draft's scripts:
   - a two-batch computation by numerical quadrature (crosschecks/t2_check.py);
   - a floating-point evaluation of the finite inequality at the benchmark size (crosschecks/bench_fft.py);
   - a recomputation of the published maximum statistic in the same arithmetic (checks/binned_max.py);
   - new certified brackets for the main theorem (checks/bracket.py).
3. **Adversarial audits by a second AI model family.** The first round had five audits, one per main claim: the main asymptotic theorem, the upper benchmark endpoints, the lower endpoints, the many-pass theorem and the fixed-noise theorem. The second round, after the rewrite, had four audits: Section 3, Section 4, Section 5 with Appendix B, and every number in the abstract, the summary box and Sections 5, 8, 9 and 11.
4. **A verification re-review** of the revised draft against the first-round items, with spot recomputation of the tables.
5. **A full replay** of the sixteen certified scripts (replay.txt) and both cross-checks.

## Verdicts on the main claims

| Claim | Verdict | Basis |
|---|---|---|
| Adaptive policies beat the conjectured pair at every finite T | Prior work, now credited to Mausberg, Shmalo and an anonymous preprint | The two-batch computation reproduces gains of 0.63%–0.89% at σ = 1 and 5.4%–5.9% at σ = 2 |
| Label exchange and finite comparison (Lemmas 3.1–3.3, Corollary 3.4) | Correct after repairs | Two audit rounds and the re-review; exact enumeration at T ≤ 5 |
| Relative asymptotics (Theorem 2.1, Corollary 2.2) | Correct after repairs, with sequence-wise constants | Two audit rounds and the re-review; finite brackets consistent with the theorem |
| Benchmark endpoints (Table 5), including 0.690 at σ = 2 with five passes | Correct as certified values; comparative claims narrowed | Replay, an independent floating-point evaluation within 1%, and an audit of all numbers |
| Many-pass transition and fixed-noise limit (Theorems 2.3 and 2.4) | No error found; not tested numerically | One audit round each, plus the re-review |

## Main findings and how they were resolved

- **Convex-order domination was argued in one paragraph.** It is now Lemma 3.3, with a full proof covering adaptive policies, fresh and reused permutations, and integrability. The second audit round asked for four clarifications: the normalised projection, the expectation convention in backward replacement, integrability through conditional mean one, and the scope of Remark 3.6. All four were made.
- **Proof gaps in Section 4.** Lemma 4.1 is expanded step by step. The noise-monotonicity proof now conditions on the complete coin sequence. The reverse-tail statement of Corollary 2.2 originally relied on a Cramér rate that need not be uniform when σ varies with T. It is now proved by an exponential-moment bound that is uniform over s² < 4ε.
- **"Sharp" overstated the result.** The title was changed. The abstract now states that the rare-event formula falls outside seven of the twelve certified intervals and the moderate-deviation formula outside all twelve. Remark 3.6 states that the finite inequality is not asymptotically tight when the number of passes is comparable to T.
- **Benchmark comparisons were not like for like.** The published maximum statistic was recomputed in the same arithmetic, and the gains of the new lower tests are measured against it: none at σ = 1 with one pass, and up to 40.3% at σ = 2. Every upper-endpoint gain and loss is now reported, with the comparator's precision and assurance. The text says the published values were transcribed, not rerun.
- **Attribution and literature.** The finite counterexamples, the batch-size reduction and the detection-boundary sources are credited where they are used. Missing primary references were added.
- **The archived comparison covered one point at T = 1,000.** The σ = 2 point was added to Table 7: the grid evaluation certifies 0.243, against 0.28989 archived.
- **Numerical and wording corrections from the second round and the re-review:**
  - a placeholder that hid two sentences;
  - the comparator's slack, now 8.53 × 10⁻⁹ as published;
  - the cross-check agreement figure;
  - outward rounding of the understatement column;
  - the explanation of the wide σ = 2 brackets;
  - scope statements in Sections 9 and 11;
  - overstated causal language about the losses.

## Extension added during review

Theorem 2.1 gives no rate for its o(1). Section 5 adds certified finite brackets at one pass, ε = 1 and σ ∈ {1, 2}, for T = 10² to 10¹², computed with outward rounding. The ratio of the certified bounds falls from 2.63 at 10³ batches to 1.07 at 10⁶ at σ = 1, and from 14.3 to 1.24 at σ = 2. A closed-form rate remains open.

## What remains open or unverified

- Mausberg's accountant and the Feldman–Shenfeld calculations were not rerun. Their values are transcribed or archived.
- Theorems 2.3 and 2.4 have no numerical test of their limit statements.
- No proof is formalised in a proof assistant.
- The cross-check quadrature reports estimated errors, not rigorous enclosures.
- Some optional suggestions were not adopted:
  - relocating the noise-floor and sampling material to appendices;
  - stating the no-amplification threshold explicitly;
  - further practitioner citations;
  - a σ = 2 stability check.
