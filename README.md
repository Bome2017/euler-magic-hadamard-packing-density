# Universal Packing Bounds and Rational Density for Hadamard–Euler Matrices

Sanjit Singh Mehat · Independent Researcher · 12 December 2026 (UTC) · Public archival release v1.0.0

For every sign Hadamard class of order n ≥ 8, one fixed representative admits infinitely many primitive integer Euler magic matrices in each specified window. The spacing of their normalized entry squares exceeds one third of the prescribed-window ceiling when ε ≤ 1/(2000n⁴), or one quarter when ε ≤ 1/(1300n²). Both statements apply to positive tolerances. Orders 12 and above use local rational density. The order-eight argument uses the rational Walsh circuit in [Paper IV, Theorem 1.1](https://github.com/Bome2017/euler-magic-dyadic-orders/releases/download/v1.0.0/Paper-IV.pdf).

For classes represented by generalized doubles of two arbitrary order-m Hadamard matrices, m ≥ 8, the efficiency exceeds (1−ε)/(1+ε) through ε = 1/200. Both the floor and that tolerance interval are independent of dimension. At certified smooth density labels, a finite family of linear programs gives the exact limiting rational efficiency.

- [Manuscript PDF](artifacts/hadamard-euler-packing-density.pdf) · [Complete LaTeX source](artifacts/hadamard-euler-packing-density-source.tar.gz)
- [Reproducibility supplement](artifacts/hadamard-euler-packing-density-supplement-v1.0.0.zip) · [Evidence and replay commands](supplement/README.md) · [Independent review record](supplement/review/REVIEW.md)
- [Source and review provenance](PROVENANCE.md) · [Contributions and AI use](AI_USE.md) · [Citation metadata](CITATION.cff) · [License scope](LICENSE.md) · [Artifact checksums](artifacts/SHA256SUMS)

The source archive has a flat layout with `main.tex` at its root. From a fresh directory containing the extracted source, run

~~~sh
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
~~~

From the top level of the extracted supplement, run

~~~sh
shasum -a 256 -c SHA256SUMS
unset PYTHONOPTIMIZE
python3 -B supplement/replay.py all
~~~

Use Python 3.10 or later and a C++17 compiler with undefined-behavior sanitization. The earlier [class theorem](https://github.com/Bome2017/euler-magic-hadamard-equivalence/releases/tag/v1.0.0) and [skew-Hadamard frame](https://github.com/Bome2017/euler-magic-skew-hadamard-near-flatness/releases/tag/v1.0.0) have public releases. The manuscript, LaTeX source, full verification supplement and checksums are available in the [public v1.0.0 release](https://github.com/Bome2017/euler-magic-hadamard-packing-density/releases/tag/v1.0.0).
