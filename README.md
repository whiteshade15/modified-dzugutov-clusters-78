# Lower-energy modified-Dzugutov clusters: 78 sizes between N = 101 and N = 250

Cyrus White (whiteshade15), 27 December 2026

Coordinates of 78 atomic clusters bound by the modified Dzugutov pair potential, a model of glass-forming liquids. For each size, the energy is lower than every public value we found on 27 December 2026: the Cambridge Cluster Database (CCD) table [1] and the later reports [3] to [8]. We may have missed a source; corrections are welcome.

## What these are, and are not

- They are local minima, checked numerically (below). Nothing is proved about global optimality, and lower structures probably exist.
- The idea is not new. Cutting Frank-Kasper phases and square-triangle tilings for this potential was already public in pull requests [8], and Doye described related sigma-like tilings for aluminium clusters [2]. What is added here is a systematic sweep over sizes.
- Some structures are close to public ones. By our comparison, those at N = 183, 197, 199-201, 203 and 205-207 are related to the public N = 195 cluster of [8] by adding or removing atoms; N = 235-238 contain the public N = 231 cluster of [8]; and N = 149, 150, 169-172 and 176 contain a rescaled CCD aluminium cluster. We found them without starting from those files.
- We left out 21 other sizes where we also have lower energies, because simple edits of public clusters give them or reach them.

## Potential

V(r) = A (r^-m - B) exp(c/(r-a)) for r < a, plus B exp(d/(r-b)) for r < b, with A = 3.00, m = 4, B = 2.109, a = 1.65, b = 1.94, c = 0.52, d = 0.55 (reduced units, as in the CCD). With it, all 248 CCD structure files give their listed energies to within 2e-6.

## Files

- `clusters/<N>.txt`: energy on the first line, then one atom per line, `x y z`.
- `public_best.tsv`: the best public value we know for each N, the CCD table value, and the source.
- `verify.py`: run `python3 verify.py` (needs numpy and mpmath, under a minute). It polishes each file by Newton steps, computes the energy with 30 digits, and checks that the Hessian has 6 zero modes and no negative one. The last line should read `TOTAL LOWER 78 of 78`. Our output is in `verification.tsv`.
- `search/`: the search code (`g++ -O3 -march=native -ffast-math -o fk fk.cpp`). Runs stop on a clock, so results vary between machines.

## Method

Take sites from a Frank-Kasper crystal (A15, sigma, Z, C14, C15) or a random decorated square-triangle tiling, anneal which N sites are occupied, relax, then repeat the annealing on the relaxed atoms plus candidate surface sites. About 86 minutes on 4 cores in total.

## Energies

| N | E (this work) | best public value found | source | difference |
|---|---|---|---|---|
| 101 | -253.015657 | -252.621530 | CCD | -0.3941 |
| 104 | -260.839722 | -260.452780 | CCD | -0.3869 |
| 109 | -274.960101 | -274.869147 | CCD | -0.0910 |
| 115 | -291.010860 | -290.935392 | CCD | -0.0755 |
| 116 | -293.960386 | -293.739063 | CCD | -0.2213 |
| 117 | -296.720478 | -296.526750 | CCD | -0.1937 |
| 118 | -299.656069 | -299.545878 | CCD | -0.1102 |
| 119 | -302.446033 | -302.316582 | CCD | -0.1295 |
| 120 | -305.368687 | -305.084568 | CCD | -0.2841 |
| 122 | -310.655376 | -310.619449 | CCD | -0.0359 |
| 137 | -351.304617 | -351.272890 | Nguyen | -0.0317 |
| 139 | -357.141202 | -356.286129 | CCD | -0.8551 |
| 140 | -359.809090 | -359.314799 | CCD | -0.4943 |
| 141 | -362.667136 | -362.361755 | CCD | -0.3054 |
| 143 | -368.378152 | -368.178403 | CCD | -0.1997 |
| 144 | -371.383407 | -371.078591 | CCD | -0.3048 |
| 149 | -385.034401 | -384.883926 | CCD | -0.1505 |
| 150 | -388.054191 | -387.614929 | CCD | -0.4393 |
| 151 | -390.729581 | -390.365274 | CCD | -0.3643 |
| 152 | -393.573819 | -393.160225 | CCD | -0.4136 |
| 153 | -396.269080 | -396.204035 | CCD | -0.0650 |
| 169 | -441.516778 | -441.287218 | Nguyen | -0.2296 |
| 170 | -444.374614 | -443.722067 | CCD | -0.6525 |
| 171 | -447.143208 | -446.028040 | CCD | -1.1152 |
| 172 | -450.040050 | -448.448178 | CCD | -1.5919 |
| 173 | -452.789650 | -451.454485 | CCD | -1.3352 |
| 175 | -458.265124 | -456.998946 | CCD | -1.2662 |
| 176 | -460.845526 | -459.634473 | CCD | -1.2111 |
| 177 | -463.696091 | -462.582660 | Olivier | -1.1134 |
| 178 | -466.537405 | -465.605637 | CCD | -0.9318 |
| 179 | -469.456372 | -468.436352 | CCD | -1.0200 |
| 180 | -472.151265 | -471.457883 | CCD | -0.6934 |
| 181 | -475.006511 | -474.416285 | CCD | -0.5902 |
| 182 | -477.683064 | -477.528650 | CCD | -0.1544 |
| 183 | -480.697300 | -480.236450 | CCD | -0.4608 |
| 184 | -483.600850 | -483.382667 | CCD | -0.2182 |
| 185 | -486.578286 | -485.649898 | CCD | -0.9284 |
| 186 | -489.291829 | -487.938005 | Nguyen | -1.3538 |
| 188 | -494.805286 | -493.064129 | Faafiti | -1.7412 |
| 189 | -497.643495 | -495.942049 | CCD | -1.7014 |
| 190 | -500.610854 | -498.979984 | CCD | -1.6309 |
| 191 | -503.341827 | -501.995425 | CCD | -1.3464 |
| 196 | -518.187151 | -516.069733 | CCD | -2.1174 |
| 197 | -520.878906 | -519.103811 | CCD | -1.7751 |
| 198 | -523.527962 | -522.120405 | CCD | -1.4076 |
| 199 | -526.338518 | -525.140946 | CCD | -1.1976 |
| 200 | -529.097384 | -527.938814 | CCD | -1.1586 |
| 201 | -532.008770 | -530.783661 | CCD | -1.2251 |
| 202 | -534.569352 | -533.926525 | CCD | -0.6428 |
| 203 | -537.438065 | -537.069482 | CCD | -0.3686 |
| 204 | -540.021852 | -539.429987 | Nguyen | -0.5919 |
| 205 | -542.891513 | -541.790514 | Nguyen | -1.1010 |
| 206 | -545.651444 | -543.980654 | Nguyen | -1.6708 |
| 207 | -548.565383 | -546.451246 | CCD | -2.1141 |
| 208 | -551.275281 | -548.756799 | Nguyen | -2.5185 |
| 209 | -554.061884 | -551.180158 | CCD | -2.8817 |
| 210 | -556.980111 | -554.186438 | CCD | -2.7937 |
| 211 | -559.567270 | -556.962163 | CCD | -2.6051 |
| 213 | -565.061956 | -562.381470 | CCD | -2.6805 |
| 214 | -567.840259 | -565.313964 | CCD | -2.5263 |
| 215 | -570.753285 | -568.335470 | CCD | -2.4178 |
| 216 | -573.488058 | -571.189098 | CCD | -2.2990 |
| 235 | -627.609843 | -625.370000 | CCD | -2.2398 |
| 236 | -630.376341 | -628.168597 | CCD | -2.2077 |
| 237 | -633.273414 | -631.074777 | CCD | -2.1986 |
| 238 | -635.836643 | -634.190226 | CCD | -1.6464 |
| 239 | -638.719376 | -637.303484 | CCD | -1.4159 |
| 240 | -641.699675 | -639.664725 | CCD | -2.0350 |
| 241 | -644.448984 | -643.847641 | PR-text | -0.6013 |
| 242 | -647.428759 | -644.221213 | Nguyen | -3.2075 |
| 243 | -650.169898 | -646.686280 | CCD | -3.4836 |
| 244 | -653.149050 | -648.935713 | Nguyen | -4.2133 |
| 245 | -655.838712 | -651.654423 | CCD | -4.1843 |
| 246 | -658.815159 | -658.352367 | PR1530 | -0.4628 |
| 247 | -661.440014 | -657.001095 | CCD | -4.4389 |
| 248 | -664.476536 | -659.725776 | CCD | -4.7508 |
| 249 | -667.099576 | -666.592121 | PR-text | -0.5075 |
| 250 | -669.885953 | -665.554781 | CCD | -4.3312 |

`PR-text` marks a value quoted in the text of the pull requests [8], for which we found no coordinates.

## References

1. J. P. K. Doye and D. J. Wales, Phys. Rev. Lett. 86, 5719 (2001); table: https://www-wales.ch.cam.ac.uk/~wales/CCD/jon/structures/mDzugutov/table.html
2. J. P. K. Doye, aluminium glue-potential clusters, arXiv:cond-mat/0301374
3. T. V. Nguyen, doi:10.5281/zenodo.24760234
4. A. Olivier, doi:10.5281/zenodo.23775350
5. A. Canli, https://github.com/arhancanli/quantavane-cluster-records
6. L. Faafiti, doi:10.5281/zenodo.25502317
7. Pull request 375 of https://github.com/elder-plinius/V3R1T4S
8. Pull requests 1512, 1524, 1525, 1530 and 1543 of the same repository

## License

CC BY 4.0, see `LICENSE`.
