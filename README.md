# How many coordinates do almost Euclidean blocks need?

Willy Nilsson · December 2026

[Read the paper](paper.pdf) · [LaTeX source](paper.tex) · [Bibliography](references.bib)

A single equivalent norm on Hilbert space answers [Gowers’s 2010 finite-block question](https://mathoverflow.net/a/14309) negatively. Its squared norm has two-sided quadratic second differences arbitrarily close to those of Hilbert space. If the Banach–Mazur distances of successive spans to Euclidean space tend to one as dimension increases, ordinary unit vectors on those spans have uniformly vanishing mass on any polynomial number of coordinates.

## Scope of verification

All three theorems have written proofs. The separate optimal support estimate counts coordinates and places no upper bound on their indices. Its lower example depends on the comparison, tolerance and dimension. Neither test proves entropy drift, compactness or the theorems.

- `verify_regular.py` checks one-sided transition jumps using exact rationals and integer square-root enclosures, including simultaneous cancellation and a diffuse tail.
- `verify_upper.py` checks finite dilation and taper cells, conditional slot counting and an order-sensitive convex norm.

## Reproduction

Use Python 3.12 with the standard library, pdfLaTeX, and a TeX installation with Latin Modern, microtype and titlesec. Run from this directory.

```sh
set -e
python3.12 -IB verify_regular.py
python3.12 -IB verify_upper.py
mkdir -p build
for pass in 1 2 3
do
  pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error -output-directory=build paper.tex
done
```

The rebuilt document is `build/paper.pdf`. TeX writes timestamps, so identical content can produce different file hashes.

## Sources and contributions

This is a focused revision of [the Hilbert space part of the project manuscript](https://github.com/WillyNilsson/ResearchReplay/blob/1a49df7b61e5cb1547ee68a9116ca8ecd73f6e8c/banach-geometry/embeddings/source/gowers.tex), with a combined entropy proof and a new quadratic perturbation. [Litvak’s Theorem 1](https://library.slmath.org/books/Book34/files/litext.pdf#page=3) supplies an earlier polynomial bound over the reals for fixed parameters. The Schreier problem is distinct.

Willy Nilsson directed the research. OpenAI ChatGPT and Codex contributed substantially to the mathematical arguments, writing, review and checks. No historical priority or peer review is claimed.
