# The Grothendieck–Serre kernel for $\mathrm{SL}_1(D)$ and stable $\mathrm{SK}_1$ in unbounded dimension over excellent regular local bases of dimension at most five

Relative localization $J(R,D)\simeq J(R_P,D_P)$

[Qian Peng](https://orcid.org/0009-0009-2486-2485) and [Peiwei Wu](https://orcid.org/0009-0008-3096-1669) · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff) · [Zenodo metadata](.zenodo.json)

## Main results

Let $(B,\mathfrak b)\to R$ be a flat local homomorphism of Noetherian regular local rings with geometrically regular fibres. Write $K=\operatorname{Frac}R$ and $P=\mathfrak bR$. Let $D$ be any Azumaya algebra over $R$.

* Theorem 1.1 proves triviality of the Grothendieck–Serre kernel for $\mathrm{SL}_1(D)$ and surjectivity of $\mathrm{SK}_1(D)\to\mathrm{SK}_1(D_K)$ when $\dim B\le5$ and either $B$ or $R_P$ is excellent. The dimension of $R$ is unrestricted. Ramification and residue primes dividing the generic index are allowed.
* Theorem 1.2 identifies $J(R,D)$ with $J(R_P,D_P)$ without excellence or dimension bounds. Here $J$ is the image of the Grothendieck group of modules supported in codimension at least two in the Grothendieck group of finite right $D$-modules torsion over $R$. For essentially smooth maps the result holds for every adjacent pair of codimension bounds.
* Theorem 5.1 proves projective vanishing for perfect coefficients on local complete intersections. Section 6 uses resolution only for supports of dimension at most three.

Section 7 gives a six-dimensional ramified example with generic index three and index one on a four-dimensional support. Section 8 exhibits a different six-dimensional ring with no regular presentation over a base of dimension at most five. The latter example is an obstruction to the presentation. The general ramified case in dimension at least six without such a presentation remains open. The stable result concerns surjectivity only.

## Reproduce the checks

Run the following commands from this directory. Python 3.8 or later and its standard library suffice. The script uses no external data or network access.

~~~sh
python3 -I -B verify.py
shasum -a 256 -c SHA256SUMS.txt
~~~

The program exits with status 0 and ends with `PASS`. The [SHA-256 manifest](SHA256SUMS.txt) covers the other six files, including the hidden Zenodo metadata file.

| Calculation | Expected result |
| --- | --- |
| Triangular substitutions | 20,511 nonzero polynomials |
| Multiplication by the Cartier equation | 120 finite degree ranges |
| Integral Čech homotopy | 9,824 basis vectors |
| Evaluation at simple quotient lines | 1,211 lines |
| Cyclic norms and twisted cubic reductions | 343 norms and 2,401 monomials |
| Intersection with primary multiples | 3,600 pairs, including 411 where the universal intersection fails |
| Polar form and the two nodal examples | Rank 6, then 157 and 214 affine points |

The program also checks signs, twist endpoints, exceptional intersection degrees, dimension inequalities and sample annihilators. These checks concern finite instances. The proofs of flatness, section selection, localization, resolution-based vanishing and the general theorems are mathematical arguments in the paper.

## Build the paper

The bibliography is included in the source. With a standard TeX Live installation, run

~~~sh
mkdir -p build
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build main.tex
~~~

The rebuilt PDF and auxiliary files stay in the build directory. The checksum manifest refers to the distributed files.
