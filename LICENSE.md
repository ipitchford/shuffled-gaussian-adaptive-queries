# Licences

## Text, figures, data produced here and documentation: CC0 1.0

To the extent possible under law, the author (Anonymous) has waived all copyright and related or neighbouring rights to the manuscript, its figures, the one-page guide, the CSV files and logs produced here, and the documentation in this package. Full legal text: <https://creativecommons.org/publicdomain/zero/1.0/legalcode>.

## Code: MIT

The Python files (build_tables.py, verify.py, make_figures.py, make_brief.py, checks/*.py and crosschecks/*.py) are released under the MIT licence (licences/MIT.txt), copyright (c) 2026 Anonymous. Anyone may also treat them as covered by the CC0 waiver above.

## Third-party data

- checks/fsdata.json is the archived file results/gaussian_single_pass.json from the repository of Feldman and Shenfeld, copied unchanged (provenance and hashes in evidence.md). It is distributed under their MIT licence, reproduced in checks/fslicense.txt, which must accompany it.
- mausberg-table-I.csv transcribes 24 numerical endpoints from Table I of Mausberg (2026), with citation. No text or figures of that work are reproduced.

## Software used but not redistributed

The checks call GNU MPFR and GNU GMP (LGPLv3 or later) through ctypes, and the cross-checks use numpy, scipy and mpmath (BSD-style licences). Users install these separately. None of them is redistributed here.

## Fonts embedded in the PDF files

- Latin Modern (text and mathematics in shuffled-gaussian-privacy.pdf): GUST Font License, licences/GUST-FONT-LICENSE.txt.
- AMSFonts (msam10, msbm10 symbols): SIL Open Font License 1.1, <https://openfontlicense.org>.
- DejaVu Sans and DejaVu Serif (figures and privacy-decisions.pdf): Bitstream Vera and DejaVu licence, licences/DEJAVU-FONT-LICENSE.txt.
