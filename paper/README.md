# Part VI: the paper

Abdoulaye Thiam, **Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms**, preprint, January 2027.

**[PDF, 119 pages](Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf)**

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

Back to the [main page of the repository](../README.md), with the abstract and with colour figures of the same examples.

## Figures of the paper

<p align="center"><img src="figures/figure_01.png" width="720" alt="Figure 1 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_02.png" width="720" alt="Figure 2 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_03.png" width="720" alt="Figure 3 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_04.png" width="720" alt="Figure 4 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_04_dimension_spectrum.csv">figure_04_dimension_spectrum.csv</a></sub></p>

<p align="center"><img src="figures/figure_05.png" width="720" alt="Figure 5 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_06.png" width="720" alt="Figure 6 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_06_forward_backward.csv">figure_06_forward_backward.csv</a></sub></p>

<p align="center"><img src="figures/figure_07.png" width="720" alt="Figure 7 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_07_finite_fluctuation.csv">figure_07_finite_fluctuation.csv</a></sub></p>

<p align="center"><img src="figures/figure_08.png" width="720" alt="Figure 8 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_08_uncertainty.csv">figure_08_uncertainty.csv</a></sub></p>

<p align="center"><img src="figures/figure_09.png" width="720" alt="Figure 9 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_10.png" width="720" alt="Figure 10 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_10_horseshoe_measures.csv">figure_10_horseshoe_measures.csv</a></sub></p>

<p align="center"><img src="figures/figure_11.png" width="720" alt="Figure 11 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_12.png" width="720" alt="Figure 12 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_13.png" width="720" alt="Figure 13 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_13_subaction.csv">figure_13_subaction.csv</a></sub></p>

## Tables of the paper

<p align="center"><img src="figures/table_1.png" width="720" alt="Table 1 of the paper with its caption"></p>

<p align="center"><img src="figures/table_2.png" width="720" alt="Table 2 of the paper with its caption"></p>

<p align="center"><img src="figures/table_3.png" width="720" alt="Table 3 of the paper with its caption"></p>

<p align="center"><img src="figures/table_4.png" width="720" alt="Table 4 of the paper with its caption"></p>

## Programs

The programs are in the folder [`programs`](programs), and what they print is in the folder [`data`](data).

| Program | What it computes | Recorded run |
|---|---|---|
| `p6_verify.py` | Section 7, Figures 1, 5, 9, 11 and 12 (145 comparisons) | 145 of 145 checks pass, 117 of 117 printed values found in the source |
| `p6_validated_bowen.py`, `p6_certified.py` | the root of Bowen's equation and Table 4, in interval arithmetic (proof) | ran to its end |
| `p6_sharp.py` | Proposition 7.2 (proof), Tables 3 and 4, Figure 11, the comparison with periodic points; Propositions 6.7 and 6.13 and Theorem 6.11(b) in an example | ran to its end |
| `p6_spectrum.c`, `p6_periodic.c` | the Lyapunov spectrum, and the root of Bowen's equation from the periodic points, in quadruple precision; `p6_sharp.py` compiles and runs them |  |
| `p6_graphs.py` | the points of Figures 4, 6 to 8, 10 and 13 | ran to its end |
| `p6_bowen.py`, `p6_tu_bounds.py` | the pressure function, and bounds for it near the root of Bowen's equation, in floating point arithmetic | ran to its end |
| `p6_figures.py` | the picture files of the figures, with `figtools.py`, `threads.c`, `fields.c` and `surface_render.c` | all picture files equal to those of the paper |

`checks.py` and `graphs.py` are helper files.

A printed decimal is compared at the precision printed: a value that ends in an ellipsis must be a truncation of the computed value, any other value must be its rounding.

### How to run

```
cd programs
pip install -r requirements.txt
python p6_validated_bowen.py               # one program, prints its results
python p6_graphs.py --write curves         # the points of the curves of the figures
FIGURES_OUT=pictures python p6_figures.py  # the picture files of the figures (needs GCC)
```

`p6_verify.py` and `p6_sharp.py`, and `p6_graphs.py` without `--write`, compare their results with the numbers in the LaTeX source of the paper. They look for the file `Part_VI.tex` in the folder that is named in the environment variable `SERIES_TEX_DIR`.

The C programs are compiled with

```
gcc -O2 -o p6_spectrum p6_spectrum.c -lquadmath -lm
gcc -O2 -o p6_periodic p6_periodic.c -lquadmath -lm
```

### Which function draws which figure

| Figure | Function | Picture files |
|---|---|---|
| 1 | `closing_orbits`, `closing_torus`, `closing_bounds` | `closing_orbits.pdf`, `closing_torus.pdf`, `closing_bounds.pdf`, `closing_scale.pdf` |
| 3 | `spectrum` | `spectrum_minima.pdf`, `spectrum_curve.pdf` |
| 9 | `cookie_cutter` | `cookie_cutter_map.pdf`, `cantor_levels.pdf`, `horseshoe_set.pdf`, `cantor_rates.pdf`, `bar_rates_v.png` |
| 10 | `measures` | `cantor_function.pdf`, `quotients.pdf`, `bar_quotients_v.png` |

## Data

**Coordinates of the curves.** Each file has the columns `curve`, `x` and `y`, or the two end points `x1`, `y1`, `x2`, `y2` of segments and the two corners of rectangles, with the numbers of the LaTeX drawing of the figure. They are the values on its axes, up to a change of unit in some figures.

| File | Figure | Curves | Points |
|---|---|---|---:|
| [`figure_04_dimension_spectrum.csv`](data/figure_04_dimension_spectrum.csv) | 4 | 2 | 168 |
| [`figure_06_forward_backward.csv`](data/figure_06_forward_backward.csv) | 6 | 5 | 469 |
| [`figure_07_finite_fluctuation.csv`](data/figure_07_finite_fluctuation.csv) | 7 | 4 | 344 |
| [`figure_08_uncertainty.csv`](data/figure_08_uncertainty.csv) | 8 | 1 | 16 |
| [`figure_10_horseshoe_measures.csv`](data/figure_10_horseshoe_measures.csv) | 10 | 3 | 768 |
| [`figure_13_subaction.csv`](data/figure_13_subaction.csv) | 13 | 12 | 219 |
| [`part6_figure1_sums.txt`](data/part6_figure1_sums.txt) | 1 | sums | |

**What the programs print.** [`p6_bowen.txt`](data/p6_bowen.txt), [`p6_certified.txt`](data/p6_certified.txt), [`p6_graphs.txt`](data/p6_graphs.txt), [`p6_results.md`](data/p6_results.md), [`p6_sharp.txt`](data/p6_sharp.txt), [`p6_tu_bounds.txt`](data/p6_tu_bounds.txt), [`p6_validated_bowen.txt`](data/p6_validated_bowen.txt), [`p6_verify.txt`](data/p6_verify.txt). The file `p6_results.md` has all comparisons one by one.

© 2027 Abdoulaye Thiam. The paper, the figures, the tables, the programs and the data are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). Everybody may use, change and share them, on the condition that the author is named.
