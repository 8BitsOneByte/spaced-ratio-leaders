# The first eighty lengths and near ties for spaced big-descent ratios

[Read the manuscript](leaders.pdf) · [LaTeX source](leaders.tex)

The ranking problem fixes a spacing and the distance from the right edge of a big-descent row, then varies the length. This paper gives sharp deterministic comparisons and laws for the gap between the first two ranks. The proofs allow exact ties. Whether every ray has a unique maximizer remains open.

The analytic inputs on the shape and location of single-ray peaks are identified in the paper and come from [Weighted concavity and the location of spaced big-descent ratios](https://github.com/8BitsOneByte/spaced-big-descent-ratios).

## Finite ranking and derivatives

The first command needs only the Python standard library. It reads candidate locations in `peaks.bin` as pairs of unsigned little-endian 16-bit integers in lexicographic order of (r,j). It verifies admissibility and all four strict comparisons using exact integer coefficients rebuilt by an automaton. The other checks use python-flint 0.9.0, SymPy 1.14 and mpmath 1.3.

```sh
python -B rank_verify.py
python -B constants.py
python -B independent.py
python -B direction.py
python -B sector.py
python -B audit.py
```

Expect 337,725 finite ranking cases through slack 1,424. The derivative tests use rational intervals, with 39 and 35 leaves. The audit checks coverage in both CSV files, recomputes the three integer sample values for every strip via binary words and regenerates all coefficients for 41 strips. It does not replace full coefficient verification.

## Full polynomial verification

Use fresh filenames. The fourth integer argument controls the worker count. These are the two longest jobs. The programs check every coefficient before logging its digest.

```sh
python -B -u strips.py 1 1802 1802 8 new-right.csv
python -B -u left_strips.py 3 1802 1900 6 new-left.csv
```

Compare the first four columns against [shift113.csv](runs/shift113.csv) and [left.csv](runs/left.csv) respectively. The last column measures elapsed seconds. Expect 3,602 and 1,800 rows, with 13,410,466 and 9,752,400 strictly positive coefficients. A digest is computed from consecutive positive integer coefficients in ascending degree, each written in minimal unsigned big-endian form preceded by its byte length as a four-byte big-endian integer.

## Numerical tables and illustrations

```sh
python -B exact.py 48 96 192 384 768 1024 1536 2048
python -B profile.py
python -B draw.py new-profiles.tex
python -B rare.py new-rare-curve.tex
```

The numerical integration and grid tests in the last script illustrate the extreme-count law. The analytic proof of the finite part does not depend on this quadrature. The paper includes the original figure sources.

## Integrity and typesetting

The file `SHA256SUMS` lists the SHA-256 digest of every other file as distributed. Check it before generating new outputs. On systems with GNU coreutils run `sha256sum -c SHA256SUMS`. Work in the extracted directory. All commands use Python 3 with assertions enabled. The recorded runs used Python 3.13.7. Timings and parallel completion order can vary.

For a new PDF, create an empty build directory and run the two passes below. The supplied PDF is in the top directory.

```sh
mkdir build
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build leaders.tex
pdflatex -interaction=nonstopmode -halt-on-error -no-shell-escape -output-directory=build leaders.tex
```
