# PPT states, range geometry and Schmidt number

**Research preprints · 28 December 2026 · open for independent review**

How small can a bipartite system be if **every** vector in a PPT state's range must be highly entangled? How large a Schmidt number can a PPT state have when its range **does** contain low-rank vectors? These two manuscripts study the distinction through explicit examples and dimension bounds.

| Manuscript | Read | Check |
|---|---|---|
| A four-by-six PPT state with minimum Schmidt rank three in both ranges | [PDF](four-six/output/pdf/schmidt-number-four-six.pdf) · [Proof](four-six/PROOF.md) · [LaTeX](four-six/main.tex) | [Exact inputs and interval checks](four-six/README.md) |
| Schmidt numbers of PPT states and their partial transposes | [PDF](skew/output/pdf/schmidt-number-six.pdf) · [LaTeX](skew/main.tex) | [Rectangles and seven levels](wronskian/README.md) · [Nine and ten levels](exterior/README.md) |

For a short entry point, see [the five-by-six example](FIVE-BY-SIX.md) and §7 of the second manuscript. The two papers can be read independently.

## 1. A range with no Schmidt-rank-one or Schmidt-rank-two vector

Write $\Gamma$ for partial transpose on the second party. For a nonzero positive operator $R$, let $r_{\min}(R)$ be the minimum Schmidt rank of a nonzero vector in its range. All decompositions and ranges are over the complex numbers.

[Singh and Arvind, §§IV and VI](https://arxiv.org/pdf/2611.30097#page=5) ask whether a rank-eight PPT state on $4\times 6$ can have $r_{\min}\ge 3$. The first manuscript gives a computer-assisted affirmative answer on both sides of partial transpose:

$$
\operatorname{rank}\rho=\operatorname{rank}\rho^\Gamma=8,\qquad
r_{\min}(\rho)=r_{\min}(\rho^\Gamma)=\operatorname{SN}(\rho)=\operatorname{SN}(\rho^\Gamma)=3.
$$

Together with the exclusions in that paper, a [five-by-five construction](four-six/TRACE101.md) and local embeddings, this yields a classification. For $m\le n$, the property is possible exactly when $m=4,\ n\ge6$ or $m\ge5$. The same dimensions work if only the original range must satisfy it.

Both Gram factors are singular as operators on the physical input space. The files in `four-six/` give centers for a certified contraction. The exact state is defined by the limit. The two-sign argument in §3.2 removes the auxiliary variables. The polynomial test in §4 excludes low-rank vectors over the entire complex range.

## 2. Constructing high Schmidt numbers in smaller dimensions

Let $M(m,n)$ be the largest Schmidt number of a PPT state on $\mathbb C^m\otimes\mathbb C^n$. The pair $(k,2)$ gives the Schmidt numbers of the state and its partial transpose.

* [§7](skew/wronskian.tex) gives $(m-1,2)$ on $m\times(2m-4)$ for every $m\ge4$.
* [§8](skew/pivotal.tex) gives $(k,2)$ if $m,n\ge4$, $3\le k\le\min(m,n)$ and $(m-k+1)(n-k+1)\ge m+n-4$. In particular $M(d,d)\ge d-\lfloor\sqrt{2d-5}\rfloor$ for $d\ge4$.
* [§13](skew/odd.tex) gives $((d+3)/2,2)$ in every odd square dimension $d\ge7$. At seven levels it improves on the §8 bound.
* [§14](support-lift/PROOF.md) characterizes attainable operator ranks under the additional conditions of positive definite partial transpose and a specified lower bound on the Schmidt rank of every nonzero range vector.

| Local dimensions | Lower bound from [Johnston and Lovitz, Theorem 1](https://arxiv.org/pdf/2609.11849#page=2) | Pair realized here |
|---|---:|---:|
| 5 by 6 | 3 | (4, 2) |
| 6 by 8 | 4 | (5, 2) |
| 7 by 7 | 4 | (5, 2) |
| 9 by 9 | 5 | (6, 2) |
| 10 by 10 | 6 | (7, 2) |
| 13 by 13 | 8 | (9, 2) |

The table compares one specific formula. Each example proves a lower bound on the maximum. The [general square maximum problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/1993) remains beyond these results.

### Related work and scope

The constructions build on [Johnston and Lovitz](https://arxiv.org/abs/2609.11849), [Singh](https://arxiv.org/abs/2612.20617) and earlier work on local extensions by [Krebs and Gachechiladze](https://arxiv.org/abs/2509.07086). [QingyunQian's public PC-90188 solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/2359) already gives the six-level lower bound four via a shifted rank-fourteen construction. [Konstantin, Appendix A](https://doi.org/10.5281/zenodo.25297431) gives a rank-seven four-level example. We make no priority claim for those results.

Additional data include the [six-level rank-eleven example](six-rank11/PROOF.md), [two](six-rank14/PROOF.md) [rank-fourteen examples](six-dyadic/PROOF.md), [global witnesses](quartic/PROOF.md) and [short ensembles](length/README.md). Minimal rank claims here assume positive definite partial transpose.

## Reproduce the finite checks

Use Python 3.10 or later with assertions enabled. From the repository root:

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 wronskian/verify.py 5
python3 four-six/verify.py
sh check.sh
~~~

For the additional independent checks with Arb ball arithmetic:

~~~sh
python3 -m pip install -r requirements-arb.txt
sh check.sh --arb
~~~

Set `PY` to an absolute Python executable to override the default for shell scripts. The checks require no external optimization service or solver. Finite computations verify identities, inequalities and certificate inputs. The arguments about arbitrary complex decompositions, convergence and all dimensions require the mathematical proofs.

To rebuild the PDFs, install pdfLaTeX, Biber and the LaTeX packages in the two preambles, including newtx. Then run:

~~~sh
python3 -m pip install -r requirements-pdf.txt
sh four-six/build.sh
sh skew/build.sh
~~~

## Review status

These manuscripts and programs were developed with AI assistance. They have not undergone independent peer review. Corrections and relevant prior work are welcome through [issues](https://github.com/hbyphy/ppt-schmidt-constructions/issues). Please identify the manuscript, section or checker and the step in question.
