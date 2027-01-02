# Multifractal analysis and fluctuation theorems

The paper with its programs, data, tables and figures

> Abdoulaye Thiam, **Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms**, preprint, January 2027. Part VI of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.
>
> **[Open the paper (PDF, 119 pages)](paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf)**

| | |
|:---|:---|
| **Comments** | 119 pages, 13 figures, 4 tables. Part VI of a six-part series. This version of January 2027 is newer than the versions on arXiv |
| **Key words and phrases** | SRB measures, multifractal analysis, Livšic theorem, fluctuation theorems, Axiom A diffeomorphisms, dimension spectrum |
| **Subjects** | Dynamical Systems (math.DS); Mathematical Physics (math-ph); Probability (math.PR) |
| **MSC classes** | 37D35, 37D20, 37C40, 37C45, 37A25 |
| **Cite as** | [arXiv:2604.18931](https://arxiv.org/abs/2604.18931) [math.DS] |
| **DOI** | [10.48550/arXiv.2604.18931](https://doi.org/10.48550/arXiv.2604.18931) |
| **ResearchGate** | [researchgate.net/publication/404203449](https://www.researchgate.net/publication/404203449) |
| **License** | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

Author: Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA, athiam@allenuniversity.edu

<p align="center"><img src="figures/cookie_cutter.png" width="900" alt="An expanding map with two branches and the construction of its Cantor set"></p>

**Figure 1.** The horseshoe of Section 7 along the expanding direction. (a) The map $`T`$, its fixed points (largest exponent $`\log\,3`$) and its orbit of period 2 (smallest exponent $`0.9360\dots`$). (b) The intervals of the levels 1 to 8 that shrink to the Cantor set $`C`$; the colour shows their mean rate of contraction.

## Abstract of the paper

This last Part of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems treats the cohomological equation, the dimension theory along the unstable direction, the conditional measures of the Sinai-Ruelle-Bowen measure, and the fluctuations of the contraction of volume. The theorem of Livšic is proved with an explicit Hölder constant, and also in a finite form: a Hölder function whose sums over the periodic orbits of bounded period are small is close to a coboundary, with a closed formula for the error. Bowen's theorem on the Anosov diffeomorphisms which preserve a smooth measure follows. For basic sets with one-dimensional unstable direction the unstable slices of a Markov partition are regular sets, whose dimension is the root of Bowen's equation. The conditional measures of an equilibrium state on these slices have dimension equal to its entropy divided by its unstable Lyapunov exponent, and this ratio is one exactly when Pesin's entropy formula holds. The dimensions of the level sets of Birkhoff averages, of Lyapunov exponents and of pointwise dimensions are Legendre transforms of pressure functions, also at the ends of the spectra. In every unstable dimension the conditional measures of the Sinai-Ruelle-Bowen measure of an attractor are absolutely continuous, and we determine their densities, with bounds which depend only on the data of hyperbolicity. The proof uses leaf measures and estimates in charts, without the differentiability of the unstable manifolds and without any regularity of the stable holonomy. For transitive Anosov diffeomorphisms we prove the fluctuation theorem of Gallavotti and Cohen and an inequality of the same form for every finite time. If the attractor is not the whole manifold, a time reversal relates the volume near the attractor to the volume near its mirror image. A horseshoe with nonlinear expansion illustrates the results; the root of its Bowen equation is enclosed to 25 decimal places in interval arithmetic. The constants are closed formulas in the data of the basic set and of a Markov partition. They are uniform, but far from sharp.

## What is computed here

The last Part of the series treats the theorem of Livšic, the dimension theory along the unstable direction, the conditional measures of the SRB measure, and the fluctuations of the contraction of volume. The programs compute its examples.

**A horseshoe with nonlinear expansion** (`horseshoe.py`). The expanding direction is the map $`T`$ with the inverse branches $`x/3 + x^{2}/12`$ and $`(2 + x)/3`$; its invariant Cantor set $`C`$ has the dimension $`t_{u}`$, the root of Bowen's equation $`p(t) = 0`$. The programs find the pressure $`p`$ by collocation at Chebyshev points, the Lyapunov spectrum, the equilibrium measures, and a sub-action. The enclosure

```math
0.7037903522088950222433196 < \dim\,C < 0.7037903522088950222433197
```

is proved by the function `prove_root()` in interval arithmetic (mpmath), with the method of Appendix E of the paper. The periodic points of $`T`$ give the same number in a different way.

**The fluctuation theorem of Gallavotti and Cohen** (`fluctuation.py`). For the map $`g(x_{1}, x_{2}) = (2x_{1} + x_{2} + \delta\,\sin(2\pi x_{1})/(2\pi), x_{1} + x_{2})`$ of the torus with $`\delta = 0.8`$, the map $`F = g \times g^{-1}`$ is reversible. The growth rates of $`\exp(s S_{n}\varsigma)`$, where $`\varsigma = -\log\lvert\mathrm{det}\,Dg\rvert`$ is the contraction of volume, are the eigenvalues of operators in the Fourier basis; the fluctuation relation is also tested with simulated orbits.

## Figures

*Figure 1 stands at the top of this page.*

<p align="center"><img src="figures/lyapunov_spectrum.png" width="900" alt="Pressure function with its zero, and Lyapunov spectrum"></p>

**Figure 2.** (a) The pressure $`p(\tau)`$ of $`-\tau\,\log\,T'`$. Its value at 0 is the entropy $`\log\,2`$, its zero 0.70379 is the dimension of $`C`$. (b) The dimension $`D(a)`$ of the set of points with the Lyapunov exponent $`a`$, and the largest entropy $`h(a)`$ of an invariant measure with this exponent. The points are the rows of Table 3 of the paper.

<p align="center"><img src="figures/convergence.png" width="900" alt="Errors of the collocation method and of the periodic point method"></p>

**Figure 3.** Two independent methods. (a) The error of the pressure found by collocation at $`N`$ Chebyshev points, computed with 75 digits. (b) The error of the dimension found from the periodic points of period at most 2, ..., 10 (up to 2046 points).

<p align="center"><img src="figures/equilibrium_measures.png" width="900" alt="Distribution functions and cylinder masses of three equilibrium measures"></p>

**Figure 4.** Three invariant measures on $`C`$. (a) The distribution function of the measure of maximal entropy. (b) The distribution functions of the measure of full dimension and of the equilibrium state of $`\varphi^{u}`$, minus the first one. (c) The binary logarithm of $`2^{n}`$ times the mass of the intervals of level $`n`$, for the equilibrium state of $`\varphi^{u}`$.

<p align="center"><img src="figures/sub_action.png" width="900" alt="Auxiliary functions of the proof that the orbit of period 2 has the smallest exponent"></p>

**Figure 5.** The sub-action of Proposition 7.2. (a) The functions $`W_{1}`$ and $`W_{2}`$ and their minimum $`V`$ on the two intervals of level 1. (b) The function $`\log\,T'`$ is never smaller than $`\chi_{-} + V\circ T - V`$, with equality exactly on the two middle intervals; hence the orbit of period 2 has the smallest Lyapunov exponent.

<p align="center"><img src="figures/multifractal_spectra.png" width="900" alt="Masses and dimension spectrum of a Bernoulli measure, and dimensions of level sets"></p>

**Figure 6.** Linear horseshoes, where all functions have closed formulas. (a), (b) The masses of the Bernoulli measure (0.7, 0.3) on the intervals of level 9 of the Cantor set of Cantor, and its dimension spectrum with the upper bound of Corollary 5.7. (c), (d) For a horseshoe with four branches: the functions $`T_{a}(q)`$, and the dimension $`D(a) = \min\,T_{a}`$ of the set of points where the averages tend to $`a`$.

<p align="center"><img src="figures/fluctuation_theorem.png" width="900" alt="Symmetric growth rate of the contraction of volume and the two rate functions"></p>

**Figure 7.** The fluctuation theorem for $`\delta = 0.8`$. (a) The growth rates $`P^{+}`$ of $`g`$ and $`P^{-}`$ of $`g^{-1}`$, and the growth rate of $`F = g \times g^{-1}`$, which is symmetric with respect to $`s = -1/2`$. (b) The rate functions of the averages of $`\varsigma`$; their difference at $`a`$ is equal to $`a`$, and their zeros are the means 0.2195 and -0.1819.

<p align="center"><img src="figures/fluctuation_relation.png" width="900" alt="Distribution of the entropy production for finite times and the fluctuation relation"></p>

**Figure 8.** Finite times. (a) The distribution of $`S_{n}\varsigma_{F}`$ for the SRB measure of $`F`$, from 4 800 000 simulated orbits (values with fewer than ten orbits are not drawn). (b) The logarithm of the quotient of the densities at $`t`$ and $`-t`$, with two standard errors: it is equal to $`t`$ up to a bounded correction. (c) The mean $`\Sigma_{n}`$ times the relative variance of $`S_{n}\varsigma_{F}`$ with respect to the volume, for $`n = 1, \dots , 16`$. The numbers fall below 2, but they stay above the lower bound of the paper.

## Tables

The program `check_tables.py` compares 81 numbers that are printed in the paper with the values computed here; all agree (`data/printed_and_computed.csv`).

The pressure function $`p(\tau)`$ and the Lyapunov spectrum of the horseshoe (Table 3 of the paper): $`a = -p'(\tau)`$, $`h(a) = p(\tau) + \tau a`$, $`D(a) = h(a)/a`$.

| $`\tau`$ | $`p(\tau)`$ | $`a`$ | $`h(a)`$ | $`D(a)`$ |
|---:|---:|---:|---:|---:|
| -8 | 8.87871147 | 1.06711494 | 0.34179197 | 0.32029537 |
| -4 | 4.70096827 | 1.02071209 | 0.61811989 | 0.60557712 |
| -2 | 2.68018924 | 1.00101954 | 0.67815016 | 0.67745947 |
| -1 | 1.68313729 | 0.99331048 | 0.68982680 | 0.69447249 |
| 0 | 0.69314718 | 0.98686341 | 0.69314718 | 0.70237398 |
| $`t_{u}`$ | 0.00000000 | 0.98297267 | 0.69180668 | 0.70379035 |
| 1 | -0.29094223 | 0.98147481 | 0.69053258 | 0.70356628 |
| 2 | -1.27008964 | 0.97694883 | 0.68380801 | 0.69994251 |
| 4 | -3.21651038 | 0.96984436 | 0.66286705 | 0.68347776 |
| 8 | -7.07556738 | 0.96049370 | 0.60838224 | 0.63340576 |
| 16 | -14.71479988 | 0.95052115 | 0.49353851 | 0.51922938 |

Enclosures of the pressure in interval arithmetic (`data/interval_enclosures.csv`). The lower and the upper bound of $`p(t)`$ agree in all digits that are printed here:

| $`t`$ | $`p(t)`$ | upper bound minus lower bound |
|:---|---:|---:|
| 0.7037903522 | $`8.7435638015434474259590\cdot10^{-12}`$ | $`7.57\cdot10^{-52}`$ |
| 0.7037903523 | $`-8.955370361797278004330\cdot10^{-11}`$ | $`7.57\cdot10^{-52}`$ |
| 0.7037903522088950222433196 | $`2.6007273081213023711300\cdot10^{-26}`$ | $`7.57\cdot10^{-52}`$ |
| 0.7037903522088950222433197 | $`-7.228999433832453579522\cdot10^{-26}`$ | $`7.57\cdot10^{-52}`$ |
| 1 | -0.290942225618742608397 | $`2.29\cdot10^{-51}`$ |

The fluctuations of the contraction of volume for $`\delta = 0.8`$ (Sections 6.4 and 6.7):

| Quantity | paper | computed here |
|---|---:|---:|
| $`P^{+}(1)`$ | 0.400 | 0.4003 |
| $`P^{+}(-2)`$ | 0.271 | 0.2708 |
| mean of $`\varsigma`$ for $`\mu^{+}`$ | 0.2195 | 0.2195 |
| mean of $`\varsigma`$ for $`\mu^{-}`$ | -0.1819 | -0.1819 |
| mean of $`\varsigma_{F}`$ | 0.4014 | 0.4014 |
| $`\Sigma_{n}`$ times the relative variance, $`n = 1`$ | 2.003 | 2.0026 |
| the same, $`n = 16`$ | 1.78 | 1.7810 |
| asymptotic variance divided by the square of the mean | 4.35 | 4.354 |

## Contents

| File | Contents |
|:---|:---|
| **[The paper (PDF)](paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf)** | Version of January 2027, 119 pages |
| [`paper/figures/`](paper/figures/) | The 13 figures and the 4 tables of the paper as pictures |
| [`paper/programs/`](paper/programs/) | The programs that are named in the paper |
| [`paper/data/`](paper/data/) | What these programs print, and the coordinates of the curves in the figures of the paper |
| **Programs** |  |
| [`horseshoe.py`](horseshoe.py) | Collocation method, equilibrium measures, sub-action, interval arithmetic, periodic points, closed formulas for linear horseshoes |
| [`fluctuation.py`](fluctuation.py) | Operators in the Fourier basis, relative variance, simulated orbits of $`g`$ and of its inverse |
| [`make_data.py`](make_data.py) | Writes the tables of `data/` |
| [`figures.py`](figures.py) | Draws the figures of `figures/` |
| [`plotstyle.py`](plotstyle.py) | Colours and letters of the figures |
| [`check_tables.py`](check_tables.py) | Compares the numbers printed in the paper with the computed values, and repeats the proof in interval arithmetic |
| **Data**, in the folder [`data/`](data/) |  |
| [`dimension.txt`](data/dimension.txt) | The dimension of $`C`$ with 38 digits (not all of them proved) |
| [`interval_enclosures.csv`](data/interval_enclosures.csv) | Enclosures of $`p(t)`$ for five values of $`t`$ |
| [`lyapunov_table.csv`](data/lyapunov_table.csv) | The rows of Table 3 with more digits |
| [`pressure.csv`](data/pressure.csv) | $`p(\tau)`$ for $`-1 \le \tau \le 2`$ |
| [`lyapunov_spectrum.csv`](data/lyapunov_spectrum.csv) | The spectrum for 201 values of $`\tau`$ |
| [`collocation_errors.csv`](data/collocation_errors.csv) | Errors of the collocation method |
| [`periodic_point_errors.csv`](data/periodic_point_errors.csv) | Errors of the dimension found from periodic points |
| [`equilibrium_measures.csv`](data/equilibrium_measures.csv) | Masses of the 256 intervals of level 8 for three measures |
| [`cylinder_masses.csv`](data/cylinder_masses.csv) | Masses for the equilibrium state of $`\varphi^{u}`$, levels 1 to 7 |
| [`sub_action.csv`](data/sub_action.csv) | The functions $`W_{1}`$ and $`W_{2}`$ |
| [`bernoulli_spectrum.csv`](data/bernoulli_spectrum.csv) | Dimension spectrum of the Bernoulli measure (0.7, 0.3) |
| [`four_branches.csv`](data/four_branches.csv) | Dimensions of the level sets, four linear branches |
| [`volume_contraction_pressure.csv`](data/volume_contraction_pressure.csv) | $`P^{+}(s)`$ for $`-3 \le s \le 2`$ |
| [`relative_variance.csv`](data/relative_variance.csv) | Mean and relative variance of $`S_{n}\varsigma_{F}`$, $`n = 1, \dots , 16`$ |
| [`entropy_production_histogram.csv`](data/entropy_production_histogram.csv) | Histograms of $`S_{n}\varsigma_{F}`$ from simulated orbits, $`n = 4, 8, 16`$ |
| [`printed_and_computed.csv`](data/printed_and_computed.csv) | The printed numbers beside the computed ones |

## How to repeat the computations

```
pip install -r requirements.txt
python horseshoe.py           # dimension, proof, periodic points (ten seconds)
python fluctuation.py         # growth rates and relative variance (seven seconds)
python make_data.py           # writes data/ (a few minutes)
python figures.py             # draws figures/
python check_tables.py        # compares with the tables of the paper
```

## The six Parts

| Part | Title | Paper | Programs and data |
|---|---|---|---|
| I | Equivalent Characterizations, Limit Theorems, and Sharp Stability Estimates for Gibbs Measures on Subshifts of Finite Type with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants/blob/main/paper/Thiam_2027_Part_I_Gibbs_Measures_on_Subshifts_of_Finite_Type.pdf) | [Gibbs-Measures-Explicit-Constants](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants) |
| II | The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems | [PDF](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions/blob/main/paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf) | [Topological-Pressure-and-Phase-Transitions](https://github.com/Abdoulaye2210/Topological-Pressure-and-Phase-Transitions) |
| III | From Uniform Hyperbolicity to Symbolic Dynamics through Shadowing, Markov Partitions, and the Coding of Axiom A Diffeomorphisms with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions/blob/main/paper/Thiam_2027_Part_III_Shadowing_Markov_Partitions_and_Coding_of_Axiom_A_Diffeomorphisms.pdf) | [Shadowing-and-Markov-Partitions](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions) |
| IV | Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators/blob/main/paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf) | [SRB-Measures-and-Transfer-Operators](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators) |
| V | Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities | [PDF](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms/blob/main/paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf) | [Limit-Theorems-for-Axiom-A-Diffeomorphisms](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms) |
| VI | Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms | [PDF](paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf) | this repository |

## Citation

```bibtex
@misc{Thiam2026PartVI,
  author = {Abdoulaye Thiam},
  title  = {Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and
            Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A
            Diffeomorphisms},
  year   = {2026},
  note   = {Part VI of a six-part series on the thermodynamic formalism of hyperbolic
            dynamical systems. Preprint, version of January 2027},
  doi    = {10.48550/arXiv.2604.18931},
  eprint = {2604.18931},
  archivePrefix = {arXiv}
}
```

© 2026 Abdoulaye Thiam. The paper, the programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.
