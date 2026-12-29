# The first cycle correction to the Potts gauge transition

Yitzchak Shmalo · December 2026 · research preprint

[Read the paper](potts-transition.pdf) · [LaTeX source](potts-transition.tex) · [Exact finite tests](verify.py) · [Reference results](checks.json)

For the cyclic Potts lattice gauge model with interactions on $k$-cells of $\mathbb Z^d$, the paper obtains the first term after $(k/d)\log q$ in the critical inverse temperature. It then identifies the first contribution missed by the independent-cell approximation. The coefficient comes from the oriented boundary of one elementary cube. The paper gives a finite calculation at any fixed order and controls the error when the order grows as a small power of $q$.

The proof uses the two large-$q$ phases, pressure limits and rare-component contour estimate of [Area and perimeter laws for Potts lattice gauge theories at large q, revision 37e5b87](https://github.com/yspennstate/potts-gauge-area-perimeter/tree/37e5b87d27bad07c082428ac20bb892a7f00894a). That earlier work is a preprint. The result is for fixed $d\ge3$, $2\le k<d$ and sufficiently large integer $q$. No convergence of the infinite series or nonconstant arithmetic dependence of the transition temperature is claimed.

## Reproducing the finite checks

Run the following commands at the repository root with Python 3.10 or later. No Python packages or data downloads are required.

```sh
python -I -B -X utf8 verify.py > replay.json
python -c "import json, pathlib; f=lambda name:json.loads(pathlib.Path(name).read_bytes()); assert f('replay.json')==f('checks.json'); print('All reference results match')"
```

The modular enumeration tests the rank bound and its equality cases on 41,984 family and prime pairs. A second calculation checks 121,936 coefficient vectors on individual cube boundaries at composite moduli. The program compares exact rational conditional probabilities and includes negative controls. These finite experiments do not establish the infinite-volume results.

## Building the paper

Use a TeX installation with AMS classes, TikZ, geometry, booktabs, mathtools and hyperref. Run the following command three times to resolve the reference and notation links.

```sh
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode potts-transition.tex
```

The TeX source contains the vector figures. Rebuilt PDFs can differ in timestamps and font metadata. Funding, competing interests, AI contributions and the limits of the checks appear in the paper.
