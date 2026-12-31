# Resetting and the order of arrivals

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

[Paper](proof.pdf) · [Text](proof.md) · [Work log](log.md) · [Selected actions](actions.jsonl)

Does every first-hit quantile of a Brownian searcher depend convexly on the Poisson resetting rate? We prove an equivalent formulation for mean arrival times at every finite rank, prove the ordering of optimal rates and establish a large-rate convexity result. The question for arbitrary rates remains open here.

## Reproduction

To check the two continuous rectangles and scalar inequalities in Section 10, use Python 3 and python-flint.

~~~sh
python3 -m pip install python-flint==0.9.0
python3 -B verify.py
~~~

The [verifier](verify.py) uses 90-bit real balls. It tests both children of every split and raises an exception for an unresolved box at the depth limit. The box counts may change with library precision.

To include the independent numerical comparisons, also install mpmath. The scripts were tested with Python 3.12.3. The [runner](run.sh) executes both scripts. Compare with [output.txt](output.txt).

~~~sh
python3 -m pip install mpmath==1.3.0
sh run.sh
~~~

[Independent checks](independent.py) compare the renewal transform by Talbot inversion against the integrated jump across the cut plus the pole contribution. For each parameter $y$ the script reports quantile curvature at the fractions $1-Q_r(t)$ for $t=0.1,0.74,2,8$ in that order and $r=F(y)$. The curvature derivative keeps the fraction fixed. The last line uses direct quadrature of the weighted integrals through index eight. These diagnostics sample the formulas without rigorous error bounds and play no role in the proof.

To regenerate the PDF with Pandoc, pdfLaTeX, NewTX and Source Sans, run

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, independent checks, programming and writing. The activity record is partial.
