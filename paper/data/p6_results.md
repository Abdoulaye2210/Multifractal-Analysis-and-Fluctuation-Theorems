# Part VI: verification of the numerical values

| Where | Quantity | Printed | Computed | Verdict |
|---|---|---|---|---|
| Sec. 7.2 | log rho_N(t) for N = 16, 24, 32, 48 agree to 14 decimals for t in {0, 1/4, 1/2, 3/4, 1} |  | max spread 5.23e-21 | OK |
| Sec. 7.2 | for the linear Cantor set the collocation gives log 2 - t log 3 |  | 40 digits | OK |
| Sec. 7.1 and Table 2 | t_0 = log2/log3 | 0.6309... | 0.630929753571457 | OK |
| Table 2 | k = 0: t_k | 0.630929753571 | 0.630929753571457 | OK |
| Table 2 | k = 0: p(t_k) | 7.16 · 10<sup>−2</sup> | 0.0716338118175601 | OK |
| Table 2 | k = 1: t_k | 0.703776223173 | 0.703776223172596 | OK |
| Table 2 | k = 1: p(t_k) | 1.39 · 10<sup>−5</sup> | 1.38884571128537e-5 | OK |
| Table 2 | k = 2: t_k | 0.703790352208 | 0.703790352208368 | OK |
| Table 2 | k = 2: p(t_k) | 5.2 · 10<sup>−13</sup> | 5.18004690027777e-13 | OK |
| Table 2 | k = 3: t_k | 0.703790352209 | 0.703790352208895 | OK |
| Table 2 | k = 3: /p(t_3)/ < 10^{-14} |  | p(t_3) = 7.21e-28 | OK |
| Sec. 7.3, (7.4) | t_u | 0.70379035220889... | 0.703790352208895 | OK |
| Sec. 7.3, (7.4) | dim_H Lambda = t_u + 1/2 | 1.20379035220889... | 1.2037903522089 | OK |
| Sec. 7.3, (7.5) | tau = t_u: chi^u | 0.982972674195... | 0.982972674195376 | OK |
| Sec. 7.3, (7.5) | tau = t_u: h_mu | 0.691806684583... | 0.691806684583683 | OK |
| Sec. 7.3, (7.5) | tau = t_u: d^u | 0.703790352208... | 0.703790352208895 | OK |
| Sec. 7.3, (7.5) | tau = 0: chi^u | 0.986863405695... | 0.986863405695238 | OK |
| Sec. 7.3, (7.5) | tau = 0: h_mu | 0.693147180559... | 0.693147180559945 | OK |
| Sec. 7.3, (7.5) | tau = 0: d^u | 0.702373982619... | 0.702373982619842 | OK |
| Sec. 7.3, (7.5) | tau = 1: chi^u | 0.981474807843... | 0.981474807843305 | OK |
| Sec. 7.3, (7.5) | tau = 1: h_mu | 0.690532582224... | 0.690532582224563 | OK |
| Sec. 7.3, (7.5) | tau = 1: d^u | 0.703566282808... | 0.703566282808563 | OK |
| Sec. 7.3 | d^u(mu_0) and d^u(mu_{phi^u}) are smaller than t_u by amounts of order 10^{-3} and 10^{-4} |  | differences 0.001416 and 0.0002241 | OK |
| Sec. 7.3 | P(phi^u) = p(1) | -0.29094222561874... | -0.290942225618743 | OK |
| Sec. 7.3 | e^{P(phi^u)} | 0.747558866521... | 0.747558866521451 | OK |
| Sec. 7.3 | volume rate (0.7475...)^n | 0.7475... | 0.747558866521451 | OK |
| Sec. 7.3 | a_* (exponent of the measure of full dimension) | 0.98297267 | 0.982972674195376 | OK |
| Sec. 7.3 | exponent of the measure of maximal entropy | 0.98686341 | 0.986863405695238 | OK |
| Table 3 | tau = -8: p(tau) | 8.87871147 | 8.87871146527127 | OK |
| Table 3 | tau = -8: a | 1.06711494 | 1.06711493628563 | OK |
| Table 3 | tau = -8: h(a) | 0.34179197 | 0.341791974986245 | OK |
| Table 3 | tau = -8: D(a) | 0.32029537 | 0.320295371533212 | OK |
| Table 3 | tau = -4: p(tau) | 4.70096827 | 4.70096826797378 | OK |
| Table 3 | tau = -4: a | 1.02071209 | 1.02071209349961 | OK |
| Table 3 | tau = -4: h(a) | 0.61811989 | 0.618119893975351 | OK |
| Table 3 | tau = -4: D(a) | 0.60557712 | 0.605577123962614 | OK |
| Table 3 | tau = -2: p(tau) | 2.68018924 | 2.68018923961929 | OK |
| Table 3 | tau = -2: a | 1.00101954 | 1.00101953812938 | OK |
| Table 3 | tau = -2: h(a) | 0.67815016 | 0.678150163360522 | OK |
| Table 3 | tau = -2: D(a) | 0.67745947 | 0.677459467602189 | OK |
| Table 3 | tau = -1: p(tau) | 1.68313729 | 1.6831372850846 | OK |
| Table 3 | tau = -1: a | 0.99331048 | 0.993310483145273 | OK |
| Table 3 | tau = -1: h(a) | 0.68982680 | 0.68982680193933 | OK |
| Table 3 | tau = -1: D(a) | 0.69447249 | 0.694472487348593 | OK |
| Table 3 | tau = 0: p(tau) | 0.69314718 | 0.693147180559945 | OK |
| Table 3 | tau = 0: a | 0.98686341 | 0.986863405695238 | OK |
| Table 3 | tau = 0: h(a) | 0.69314718 | 0.693147180559945 | OK |
| Table 3 | tau = 0: D(a) | 0.70237398 | 0.702373982619842 | OK |
| Table 3 | tau = t_u: p(tau) = 0.00000000 |  | 0.0 | OK |
| Table 3 | tau = t_u: a | 0.98297267 | 0.982972674195376 | OK |
| Table 3 | tau = t_u: h(a) | 0.69180668 | 0.691806684583683 | OK |
| Table 3 | tau = t_u: D(a) | 0.70379035 | 0.703790352208895 | OK |
| Table 3 | tau = 1: p(tau) | -0.29094223 | -0.290942225618743 | OK |
| Table 3 | tau = 1: a | 0.98147481 | 0.981474807843305 | OK |
| Table 3 | tau = 1: h(a) | 0.69053258 | 0.690532582224563 | OK |
| Table 3 | tau = 1: D(a) | 0.70356628 | 0.703566282808563 | OK |
| Table 3 | tau = 2: p(tau) | -1.27008964 | -1.27008964372754 | OK |
| Table 3 | tau = 2: a | 0.97694883 | 0.976948827194643 | OK |
| Table 3 | tau = 2: h(a) | 0.68380801 | 0.683808010661743 | OK |
| Table 3 | tau = 2: D(a) | 0.69994251 | 0.699942506328946 | OK |
| Table 3 | tau = 4: p(tau) | -3.21651038 | -3.21651037872721 | OK |
| Table 3 | tau = 4: a | 0.96984436 | 0.969844357683358 | OK |
| Table 3 | tau = 4: h(a) | 0.66286705 | 0.662867052006221 | OK |
| Table 3 | tau = 4: D(a) | 0.68347776 | 0.683477762957342 | OK |
| Table 3 | tau = 8: p(tau) | -7.07556738 | -7.07556738037104 | OK |
| Table 3 | tau = 8: a | 0.96049370 | 0.960493702510428 | OK |
| Table 3 | tau = 8: h(a) | 0.60838224 | 0.608382239712382 | OK |
| Table 3 | tau = 8: D(a) | 0.63340576 | 0.633405755938079 | OK |
| Table 3 | tau = 16: p(tau) | -14.71479988 | -14.7147998830484 | OK |
| Table 3 | tau = 16: a | 0.95052115 | 0.950521149670572 | OK |
| Table 3 | tau = 16: h(a) | 0.49353851 | 0.493538511680748 | OK |
| Table 3 | tau = 16: D(a) | 0.51922938 | 0.519229384692594 | OK |
| Table 3 | N = 48 and N = 64 agree for every entry |  | max difference 4.29e-36 | OK |
| Sec. 7.3 | p(0.7037903522) lies in (8.66e-12, 8.82e-12) (validated) |  | interval [8.7435638e-12, 8.7435638e-12], sup|e| = 4.0e-54, min h = 0.7956 | OK |
| Sec. 7.3 | p(0.7037903523) lies in (-8.97e-11, -8.94e-11) (validated) |  | interval [-8.9553704e-11, -8.9553704e-11] | OK |
| Sec. 7.3 and Introduction | 0.7037903522 < t_u < 0.7037903523 (validated, rounding errors enclosed) |  | p is decreasing | OK |
| Sec. 7.3 | p(0.7037903522), validated enclosure | 8.7435... · 10<sup>−12</sup> | 8.74356380154345e-12 | OK |
| Sec. 7.3 | p(0.7037903523), validated enclosure | -8.9553... · 10<sup>−11</sup> | -8.95537036179728e-11 | OK |
| Sec. 7.3, (7.4) | the fourteen printed decimals of t_u are correct: p(0.70379035220889) > 0 > p(0.70379035220890) (validated) |  | [4.93673e-15, 4.93673e-15] and [-4.893e-15, -4.893e-15] | OK |
| Sec. 7.3 | P(phi^u) = -0.29094222561874... (validated) |  | [-0.2909422256187426084, -0.2909422256187426084] | OK |
| Sec. 7.3 (strengthening) | validated 25-digit enclosure 0.7037903522088950222433196 < t_u < 0.7037903522088950222433197 |  | [2.601e-26, 2.601e-26] and [-7.229e-26, -7.229e-26] | OK |
| Sec. 7.2 | every validated enclosure of e^{p(t)} has length less than 10^{-52} |  | longest of 7 enclosures: 1.01e-53 | OK |
| Sec. 7.3 | the printed 25-digit enclosure is the validated one |  | 0.7037903522088950222433196 < t_u < 0.7037903522088950222433197 | OK |
| Sec. 7.2 | h = 1 gives 0.6309 < t_u < 0.7879 (root of 2^{-t} + 3^{-t} = 1 is 0.78788...) |  | log2/log3 = 0.630930, root = 0.787885 | OK |
| Sec. 7.3 and Prop. 7.2 | exponent of the orbit of period 2, x_1 = 46 - sqrt(2088) | 0.93604139... | 0.936041396363899 | OK |
| Sec. 7.3 | x_1 = g_1(x_2) and x_2 = g_2(x_1) for x_1 = 46 - sqrt(2088) |  | x_1 = 0.305361, x_2 = 0.768454 | OK |
| Prop. 7.2 (independent check) | the orbit of period 2 has the smallest exponent among the periodic orbits of period <= 12 |  | minimum 0.936041 at itinerary (12)^infinity | OK |
| Sec. 7.3 | chi_+ = log 3 | 1.0986... | 1.09861228866811 | OK |
| Figure 11(a) | p(tau) for -1 <= tau <= 2 (61 points) |  | max deviation 0.000050 (4 decimals printed) | OK |
| Figure 11 | marks: the exponent a_* = -p'(t_u) | 0.982973 | 0.982972674195376 | OK |
| Figure 11 | marks: t_u | 0.703790 | 0.703790352208895 | OK |
| Figure 11 | marks: chi_- | 0.936041 | 0.936041396363899 | OK |
| Figure 11 | marks: log 3 | 1.098612 | 1.09861228866811 | OK |
| Figure 11 | marks: log 2 | 0.693147 | 0.693147180559945 | OK |
| Figure 11 | these numbers are the coordinates of the marks |  | found in the drawing | OK |
| Figure 1(e) | the curve for n = 1, ..., 20 passes through the sums of lambda^{min(j, n-j)} over 0 <= j <= n for lambda = 1/2 |  | 20 values | OK |
| Figure 1(b) | the curve passes through the numbers lambda^{min(j, 12-j)}, j = 0, ..., 12, for lambda = 1/2 |  | 13 values | OK |
| Figure 1(c) | the quotients d(f^j y, f^j p)/d(y, z) and the bounds 12 lambda^{min(j, 12-j)}/(1 - lambda), lambda = (3 - sqrt5)/2, j = 0, ..., 12 |  | 13 + 13 values | OK |
| App. A, proof of Main Theorem 3.1 | sum_{j<n} lambda^{alpha min(j, n-j)} <= 2/(1 - lambda^alpha) for every n |  | lambda in {0.3, 0.5, 0.9}, alpha in {0.2, 0.5, 1}, n < 200 | OK |
| Figure 5 | P^+(0) = P^+(-1) = 0, P^+(s) = P^+(-1-s), I^+ is the conjugate of P^+ (formula of the picture), and I^+(-a) = I^+(a) + a |  | mpmath at six values of a | OK |
| Figure 5 | the mean e = P^+'(0) = 2 tanh 1 | 1.523... | 1.52318831191153 | OK |
| Figure 5 | the slope drawn at s = 0 | 1.5231883 | 1.52318831191153 | OK |
| Figure 5 | I^+(e) = 0 and I^+(-e) = e |  | 0.0 | OK |
| Figure 9(a) | the first branch -2 + (4 + 12x)^{1/2} inverts g_1, and its slope at the ends of I_1 is 60/19 and 60/31 |  | three points, to 40 digits | OK |
| Figure 12 | t = -4, N = 4: /log rho_N(t) - p(t)/ | 1.363e-03 | 0.00136267083315757 | OK |
| Figure 12 | t = -4, N = 6: /log rho_N(t) - p(t)/ | 5.133e-05 | 5.13303052137347e-5 | OK |
| Figure 12 | t = -4, N = 8: /log rho_N(t) - p(t)/ | 1.372e-07 | 1.37220611910182e-7 | OK |
| Figure 12 | t = -4, N = 10: /log rho_N(t) - p(t)/ | 2.141e-08 | 2.14080218029096e-8 | OK |
| Figure 12 | t = -4, N = 12: /log rho_N(t) - p(t)/ | 9.870e-11 | 9.87040984101905e-11 | OK |
| Figure 12 | t = -4, N = 14: /log rho_N(t) - p(t)/ | 1.930e-12 | 1.92987312119195e-12 | OK |
| Figure 12 | t = -4, N = 16: /log rho_N(t) - p(t)/ | 1.886e-14 | 1.88572569331482e-14 | OK |
| Figure 12 | t = -4, N = 20: /log rho_N(t) - p(t)/ | 8.175e-18 | 8.17529977952794e-18 | OK |
| Figure 12 | t = -4, N = 24: /log rho_N(t) - p(t)/ | 6.461e-22 | 6.46123068631235e-22 | OK |
| Figure 12 | t = -4, N = 28: /log rho_N(t) - p(t)/ | 1.430e-25 | 1.43046636281868e-25 | OK |
| Figure 12 | t = -4, N = 32: /log rho_N(t) - p(t)/ | 3.753e-29 | 3.75290499710511e-29 | OK |
| Figure 12 | t = -4, N = 40: /log rho_N(t) - p(t)/ | 6.248e-37 | 6.24782712480716e-37 | OK |
| Figure 12 | t = t_u, N = 4: /log rho_N(t) - p(t)/ | 3.298e-08 | 3.2984563323969e-8 | OK |
| Figure 12 | t = t_u, N = 6: /log rho_N(t) - p(t)/ | 9.053e-10 | 9.05327888649823e-10 | OK |
| Figure 12 | t = t_u, N = 8: /log rho_N(t) - p(t)/ | 1.572e-11 | 1.57226125128831e-11 | OK |
| Figure 12 | t = t_u, N = 10: /log rho_N(t) - p(t)/ | 8.582e-14 | 8.58155740696714e-14 | OK |
| Figure 12 | t = t_u, N = 12: /log rho_N(t) - p(t)/ | 1.572e-16 | 1.57186163959939e-16 | OK |
| Figure 12 | t = t_u, N = 14: /log rho_N(t) - p(t)/ | 3.816e-18 | 3.81569838005522e-18 | OK |
| Figure 12 | t = t_u, N = 16: /log rho_N(t) - p(t)/ | 3.374e-21 | 3.37398940901647e-21 | OK |
| Figure 12 | t = t_u, N = 20: /log rho_N(t) - p(t)/ | 2.957e-25 | 2.95664679928639e-25 | OK |
| Figure 12 | t = t_u, N = 24: /log rho_N(t) - p(t)/ | 1.512e-28 | 1.51153645102381e-28 | OK |
| Figure 12 | t = t_u, N = 28: /log rho_N(t) - p(t)/ | 8.579e-33 | 8.57930507789765e-33 | OK |
| Figure 12 | t = t_u, N = 32: /log rho_N(t) - p(t)/ | 1.312e-36 | 1.31197240139367e-36 | OK |
| Figure 12 | t = t_u, N = 40: /log rho_N(t) - p(t)/ | 9.194e-46 | 9.19444075213111e-46 | OK |
| Figure 12 | t = 1, N = 4: /log rho_N(t) - p(t)/ | 1.528e-06 | 1.52832734535034e-6 | OK |
| Figure 12 | t = 1, N = 6: /log rho_N(t) - p(t)/ | 1.558e-09 | 1.55807188678243e-9 | OK |
| Figure 12 | t = 1, N = 8: /log rho_N(t) - p(t)/ | 4.106e-12 | 4.10605748221046e-12 | OK |
| Figure 12 | t = 1, N = 10: /log rho_N(t) - p(t)/ | 3.835e-15 | 3.83451210671783e-15 | OK |
| Figure 12 | t = 1, N = 12: /log rho_N(t) - p(t)/ | 4.672e-19 | 4.67153004064102e-19 | OK |
| Figure 12 | t = 1, N = 14: /log rho_N(t) - p(t)/ | 4.447e-21 | 4.44658806645227e-21 | OK |
| Figure 12 | t = 1, N = 16: /log rho_N(t) - p(t)/ | 3.162e-25 | 3.16171744267019e-25 | OK |
| Figure 12 | t = 1, N = 20: /log rho_N(t) - p(t)/ | 5.777e-31 | 5.77703258430734e-31 | OK |
| Figure 12 | t = 1, N = 24: /log rho_N(t) - p(t)/ | 9.602e-36 | 9.60245973661278e-36 | OK |
| Figure 12 | t = 1, N = 28: /log rho_N(t) - p(t)/ | 7.130e-42 | 7.12953849934341e-42 | OK |
| Figure 12 | t = 1, N = 32: /log rho_N(t) - p(t)/ | 2.279e-47 | 2.27887648549382e-47 | OK |
| Figure 12 | t = 1, N = 40: /log rho_N(t) - p(t)/ | 6.560e-60 | 6.56011260676036e-60 | OK |
| Sec. 7.3 (Figure 12) | t = -4, N = 16: /log rho_16(t) - p(t)/ | 1.9 · 10<sup>−14</sup> | 1.88572569331482e-14 | OK |
| Sec. 7.3 (Figure 12) | t = t_u, N = 16: /log rho_16(t) - p(t)/ | 3.4 · 10<sup>−21</sup> | 3.37398940901647e-21 | OK |
| Sec. 7.3 (Figure 12) | t = 1, N = 16: /log rho_16(t) - p(t)/ | 3.2 · 10<sup>−25</sup> | 3.16171744267019e-25 | OK |
| Sec. 7.3 (Figure 12) | the differences are smaller for t = 1 than for t = -4 at every N of the figure |  | [12, 12, 12] | OK |
| Sec. 7.3 (Figure 12) | the reference value of p(1) (N = 72) lies in the validated enclosure of p(1), whose length is about 10^{-53} |  | enclosure length 1.06e-53 | OK |

145 checks: 145 OK, 0 to look at.
