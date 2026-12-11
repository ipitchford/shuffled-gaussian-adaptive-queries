# Replay receipt (release 0.1.0-candidate)

The sixteen certified scripts were replayed from a fresh extraction of the frozen candidate on 2026-12-11T19:13:05Z (ended 2026-12-11T19:15:23Z), with the README command as written:

    shasum -a 256 -c SHA256SUMS
    env OMP_NUM_THREADS=1 DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib \
      uv run --no-project --python 3.12 --with mpmath==1.3.0 python3 -B verify.py

- Environment: CPython 3.12.11 (via uv), mpmath 1.3.0, GNU MPFR 4.2.2 and GMP 6.3.0 from Homebrew, macOS arm64, one thread, assertions enabled.
- Result: every digest matched; verify.py exited 0 with all sixteen scripts PASS, and build_tables.py --test agreed with the logs. Its output equals replay.txt with the per-script wall times removed (timing lines are not compared). Wall time 138 s; peak resident memory 1.64 GB. The package files were unchanged by the run.
- Negative controls, in a disposable copy: with one digit changed in checks/finite.txt, verify.py's comparison raised "Unexpected output"; with one value changed in benchmarks.csv, build_tables.py --test failed; verify.py refused to run under python -O. The unaltered finite.py output compared equal.
- Not rerun at release: the two floating-point cross-checks in crosschecks/ (optional; they certify nothing) and `bracket.py --search` (the optional floating-point parameter search).
- After the replay only the DOI on the title page of shuffled-gaussian-privacy.tex, the rebuilt shuffled-gaussian-privacy.pdf (33 pages; text unchanged apart from the DOI), the DOI line in README.md, the release-records lines in AI_INDEX.md, SHA256SUMS and these release records changed. No script, log or data file changed.
- GitHub CI (Linux, CPython 3.12, distribution MPFR and GMP) runs `sha256sum -c SHA256SUMS` and `python3 -B verify.py` on every push and compares the output with replay.txt, timing fields excluded.
