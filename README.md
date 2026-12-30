# The edge of an active oscillator

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

[14-page note](proof.pdf) · [Text](proof.md) · [Research record](audit.md) · [Selected technical excerpts](development.jsonl)

A trapped inertial run-and-tumble particle has bounded position. Does the transform at the support edge retain periodic structure in the logarithm of its argument for every positive switching rate and damping parameter? We prove a positive periodic limit after normalization, including a possible constant limit. We exclude constant limits for all sufficiently small rates at each damping and outside a possible discrete exceptional set of rates. The universal claim remains open.

## Reproduction

Run these commands from this folder with Python 3.12.3 and python-flint 0.9.0.

~~~sh
python3 -B verify.py
python3 -B frozen.py
python3 -B moments.py
~~~

- [verify.py](verify.py) checks the explicit comparison for an interval of rates, including the constants in the product tail estimate. Five altered tests are rejected. See [verified.txt](verified.txt).
- [frozen.py](frozen.py) propagates the two-state process between bounding potentials and encloses two phase values at one rate. See [phases.txt](phases.txt). The two numbers on a line enclose a lower bound and an upper bound, respectively.
- [moments.py](moments.py) computes stationary moments through order 900, including the finite conditional transforms before the infinite product correction. See [moments.txt](moments.txt).

The existence proof, analytic dependence on switching rate, small-rate limit and reduction to high moments are in the paper. The programs do not decide the universal question. To typeset the paper with Pandoc and TeX Live, run

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
