# The Quantum Heisenberg Spin Glass

The goal of this repository is to build a library of mathematical results and proofs on the mean-field quantum Heisenberg spin glass.

The [overview paper](volumes/Heisenberg_overview_v1.pdf) states the main results and gives the location of each proof in the 19 volumes. An AI assistant can help gather the definitions and lemmas needed for a particular result, trace the argument across volumes, and explore possible extensions.

> Why do the macroscopic eigenvalues of the spin correlation matrix come in triples? Start from Theorem 5.6 of the overview. Reconstruct the argument from the joint overlap law, give the precise hypotheses, and point to the proof of each step.

The development of the library involved extensive use of AI. The proofs still need independent human verification. Readers are encouraged to check the arguments in detail, develop the results further, and write self-contained accounts. Reports of errors or gaps are welcome through GitHub Issues. Please include the relevant volume and theorem or section number.

A citation to *The Quantum Heisenberg Spin Glass* would be appreciated in any work drawing on a result, argument or program from the library. Please include a link to the version used, identify the relevant theorem or section, and cite the original sources where appropriate.

## Selected results

All theorem numbers refer to the [overview paper](volumes/Heisenberg_overview_v1.pdf). The inverse temperature $\beta$ uses the normalization in equation (1.1) of that paper.

The proof labels describe the role of computation in the mathematics. **CA** indicates a direct computer-assisted check. **Inherited** indicates reliance on an earlier computer-assisted result. **Analytic** indicates a proof without such checks.

| Result | Overview | Proof |
|---|---|---|
| For every finite $\beta$, the limiting free energy exists and is universal over i.i.d. bonds of mean zero and variance one. | [Theorem 1.1](volumes/Heisenberg_overview_v1.pdf#page=1) | Analytic |
| A polynomial variational formula gives the free energy at every temperature and the ground-state energy. | [Theorem 2.1](volumes/Heisenberg_overview_v1.pdf#page=4) | Analytic |
| The optimizing energy and entropy pairs admit a geometric characterization. | [Theorem 2.3](volumes/Heisenberg_overview_v1.pdf#page=5) | Analytic |
| Annealing ends and glass order begins at the same critical point, $6.7883596 < \beta_c < 6.7883597$. | [Theorem 3.1](volumes/Heisenberg_overview_v1.pdf#page=6) | CA |
| A single-spin variational formula gives the free energy through $\beta=8.20+\delta$ for some $\delta>0$. | [Theorem 4.1](volumes/Heisenberg_overview_v1.pdf#page=8) | CA |
| The scalar candidate is unique through $\beta=10$. | [Theorem 4.3](volumes/Heisenberg_overview_v1.pdf#page=9) | CA |
| The gap between annealed and quenched pressures opens cubically at the transition. | [Theorem 4.4](volumes/Heisenberg_overview_v1.pdf#page=9) | Inherited |
| The scalar order parameter determines the joint law of all replica overlaps in the range of the single-spin formula. | [Theorem 5.1](volumes/Heisenberg_overview_v1.pdf#page=10) | Inherited |
| The mean squared overlap has persistent sample-to-sample fluctuations for $\beta_c < \beta \le 8.6$. | [Theorem 5.5](volumes/Heisenberg_overview_v1.pdf#page=11) | Inherited |
| In the single-spin regime, the macroscopic eigenvalues of the spin correlation matrix occur in triples. | [Theorem 5.6](volumes/Heisenberg_overview_v1.pdf#page=12) | Inherited |
| In the same regime, sufficiently accurate polynomial trials recover the scalar order parameter. | [Theorem 6.2](volumes/Heisenberg_overview_v1.pdf#page=13) | Inherited |
| Variational tests characterize the possible limiting overlap laws at every positive inverse temperature. | [Theorem 6.3](volumes/Heisenberg_overview_v1.pdf#page=14) | Analytic |
| The spectral and angular contributions to the pressure gap have different leading orders near the transition. | [Theorem 7.5](volumes/Heisenberg_overview_v1.pdf#page=16) | CA |
| The total spin per site vanishes in the limit through $\beta=8.62$. | [Theorem 8.2](volumes/Heisenberg_overview_v1.pdf#page=17) | Inherited |
| Product states miss the ground-state energy by more than $0.022$ per spin in the limit. | [Theorem 8.5](volumes/Heisenberg_overview_v1.pdf#page=18) | Analytic |
| The magnitude of the limiting ground-state energy per spin is at most $0.2634$. | [Theorem 8.6](volumes/Heisenberg_overview_v1.pdf#page=18) | CA |

Theorem 4.1 gives no numerical value for $\delta$. Uniqueness in Theorem 4.3 alone does not extend the single-spin formula to $\beta=10$. Whether the overlap law of Theorem 5.1 persists at all lower temperatures remains open.

## Finding a proof

[Volume I](volumes/Heisenberg_01.pdf) presents the main arguments. Volumes II–XIX contain longer proofs, extensions and counterexamples. A code such as P024 refers to a section of one of these volumes. The [index of sections](volumes/Heisenberg_01.pdf#page=272) lists the volume and page for each code. See also the [index of notation](volumes/Heisenberg_01.pdf#page=277) and the [bibliographical notes](volumes/Heisenberg_01.pdf#page=263).

For cross-references between PDFs, keep the overview and the volumes in the same folder with the original filenames. Printed references give the same locations in PDF readers without support for links between files.

<details>
<summary>Contents of the 19 volumes</summary>

| Volume | Subject | Pages |
|---|---|---:|
| I | [Free energy, phase transition and replica geometry](volumes/Heisenberg_01.pdf) | 283 |
| II | [Prescribed means and the one-spin equation](volumes/Heisenberg_02.pdf) | 241 |
| III | [Annealing, energy and fluctuations](volumes/Heisenberg_03.pdf) | 250 |
| IV | [Cavity fields and Hamilton-Jacobi comparisons](volumes/Heisenberg_04.pdf) | 243 |
| V | [Thermal characteristics and size increments](volumes/Heisenberg_05.pdf) | 256 |
| VI | [The transition and the small-overlap regime](volumes/Heisenberg_06.pdf) | 268 |
| VII | [The scalar saddle and quantitative comparison](volumes/Heisenberg_07.pdf) | 270 |
| VIII | [Matrix responses and directional stability](volumes/Heisenberg_08.pdf) | 255 |
| IX | [Replica laws and correlation operators](volumes/Heisenberg_09.pdf) | 249 |
| X | [Blocks, labels and conditional measurements](volumes/Heisenberg_10.pdf) | 259 |
| XI | [Species and variational bounds](volumes/Heisenberg_11.pdf) | 240 |
| XII | [Scalar uniqueness and cold response](volumes/Heisenberg_12.pdf) | 238 |
| XIII | [Time dependence and alternative representations](volumes/Heisenberg_13.pdf) | 259 |
| XIV | [Thermal variations and observation of the path](volumes/Heisenberg_14.pdf) | 265 |
| XV | [Low frequencies, endpoints and skew directions](volumes/Heisenberg_15.pdf) | 237 |
| XVI | [Trace formulas and information bounds](volumes/Heisenberg_16.pdf) | 201 |
| XVII | [Spherical integrals and bond spectra](volumes/Heisenberg_17.pdf) | 206 |
| XVIII | [Powers of the partition function](volumes/Heisenberg_18.pdf) | 179 |
| XIX | [Local dynamics and finite-size tests](volumes/Heisenberg_19.pdf) | 105 |

</details>

## Checking the computations

[Appendix A](volumes/Heisenberg_01.pdf#page=257) explains how the proofs reduce to finite inequalities. The [program index](verification/INDEX.md) links the corresponding programs and reference outputs. The [verification guide](verification/README.md) explains how to reproduce all 108 calculations or select individual ones.

To run two short checks from the repository root with Python 3.12, use

```sh
python3 verification/verify_all.py --quick
```

---

The project initiators are [Hong-Bin Chen](https://hbchen-math.github.io/), [Jiaming Xia](https://www.simis.cn/jiaming-xia/), and [Haoyu Zhou](https://www.simis.cn/students/phd-2026/#:~:text=Haoyu%20Zhou). They started the project to understand the mathematics of the quantum Heisenberg spin glass. They will continue to work through some of the proofs and would be glad to collaborate with others who share this interest.
