# Computer-assisted inequalities and numerical certificates

Appendix A in [Volume I](../volumes/Heisenberg_01.pdf#page=257) explains how the estimates enter the proofs. The [program index](INDEX.md) gives the proof location, program, method, reference output and approximate running time for each calculation. Section numbers within a lettered section are local.

## A first check

Open a terminal in this directory. The following commands require only the Python 3.12 standard library.

```sh
python3 verify_all.py --integrity
python3 verify_all.py --quick
python3 test_certificates.py -v
```

The quick test recomputes the polynomial certificate in A150 and the arithmetic of the three terminal rows in P118. The last command checks that changing a coefficient, leaving part of a box uncovered, tightening a cap past the computed value or exceeding an integer threshold is detected. It works with temporary copies.

## Full verification

The recorded runs used Linux x86-64, CPython 3.12.16, GCC 14.2.0 and GMP 6.3.0, with the versions in [requirements.txt](requirements.txt). Use a writable temporary directory with permission to execute compiled programs. Install GNU C++ with C++17 and C++20 support, signed 128-bit integers, the OpenMP runtime, the undefined-behavior sanitizer and the GMP development headers and libraries including gmpxx. On Debian systems the main packages are `g++`, `libgmp-dev` and `python3-venv`. Several Python programs invoke `g++` directly.

```sh
python3 -m venv ../.venv
. ../.venv/bin/activate
python -m pip install -r requirements.txt
python verify_all.py --list
python verify_all.py --jobs 2 --logs ../verification-output
```

After installation the calculations run offline. The default run contains 40 exact calculations and 68 enclosures. For each run the driver copies the sources and data to a fresh temporary directory. It builds any required binary there, runs with assertions enabled and checks the exit status. For the two integer bounds of O075 it also compares the scaled integers directly. For the connected diagram expansion it regenerates the order-seven table and compares it with the input to the finite-difference test.

The final comparison requires the reference output line by line, ignoring line endings. A discrepancy, failed assertion or failed build returns a nonzero exit status. Use `--logs` to keep the new output and errors outside the verification directory. A change in displayed digits or in a trial vector can cause a mismatch even if an inequality remains valid. Inspect the first mismatch, the arithmetic tests and the numerical environment before drawing a mathematical conclusion. The recorded output is a comparison aid. The justification of each estimate is the reduction in the indicated proof together with the finite inequalities.

One job is the default. Two jobs allow two calculations at once. Measured durations in the index include compilation and reflect machine load. The sum of the 108 individual durations was about 57 minutes. The fractional comparison in P079 took about 15 minutes. For the most demanding oscillator calculations, reduce the number of jobs if memory is limited.

## Individual calculations

```sh
python verify_all.py --only P024
python verify_all.py --only O075 P105
python verify_all.py --only A150 P118 verify_endpoint.py
python verify_all.py --only "Chapter 8" --list
python verify_all.py --experiments --logs ../experiments
```

A section selector runs the programs indexed at that location. The reductions may also use results from other sections. An explicit selector can include an experiment, which will be labelled exploratory. The 29 exploratory runs are excluded from the default command. Their output can depend on random sampling and floating-point routines. Completion of an experiment is never treated as proof of a bound.

The [manifest](manifest.json) contains the arguments and compiler options used by the driver. It records two support programs. The oscillator driver invokes `verify_scalar_fock.cpp` with its own data. The optional `export_A150.py` generates a proposed subdivision. To regenerate that file, work in a scratch copy of the checks directory. Neither the polynomial checker nor the quick test imports the exporter.

## What the checks establish

- **Exact calculations** use finite integer, rational or symbolic operations. Some are independent checks of a table or a finite example. Such a check establishes only the stated finite result.
- **Enclosures** combine finite arithmetic with inequalities in the cited sections. These include integer rounding, Taylor tails, rectangular covers and corrected square roots. The midpoint sum in O115 uses `mpmath.iv`. The errors of quadrature and truncation are treated in the proof. In the oscillator calculation of P024, numerical routines propose data and the arithmetic tests check the resulting bounds.
- **Coverage** matters for a strict bound on a continuum. The independent A150 checker tests the polynomial identity on a determining grid of 189 points and then checks a full binary subdivision with 100 leaves. The P118 checker tests three consecutive intervals and the associated rational margins. It uses the preceding estimates of P056, P054 and P059.
- **Scope** matters for interpreting the temperature ranges. The scalar comparison reaches 8.20 with a further positive extension by compactness. No size is claimed for that extension. Scalar uniqueness through 10 is a separate conclusion.

## Integrity and inputs

The [SHA-256 list](SHA256SUMS) covers the driver, the negative controls, source code, inputs, reference outputs and documentation. The driver checks it before running. It detects accidental changes to the listed files. An independent implementation can use the exact data below and the reductions in Appendix A.

| Section | Data | Purpose |
|---|---|---|
| A086 | [loop_ten_centers.txt](checks/thermal/loop_ten_centers.txt) | Centers for 2,145 configurations |
| A150 | [A150.json](checks/independent/A150.json) | Integer coefficients and three lists of binary addresses |
| A170 | [signed_loop_centers.txt](checks/thermal/signed_loop_centers.txt) | Centers for the signed-loop test |
| N018 | [wick_connected.tsv](checks/diagrams/wick_connected.tsv) | Connected coefficients through order seven |
| P118 | [P118.tsv](checks/independent/P118.tsv) | Three rational rows from Lemma 2.1 |
| P155 | [rotation_weights.txt](checks/pressure/rotation_weights.txt) | Trial weights for the rotation comparison |

Keep the input files beside the source programs. The diagram generator has a shorter default truncation when invoked directly. Use the driver, which selects order seven and checks the table in an isolated working directory.
