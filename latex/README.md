# The Quantum Heisenberg Spin Glass

Research edition, 17 December 2026. Volume I contains 27 chapters, a guide to the logical dependencies of the main results, the bibliography for those chapters, an index of the lettered sections and an index of notation. Volumes II–XIX contain the longer proofs, extensions and counterexamples arranged by subject. All volumes are parts of one work.

## Reading

Keep the nineteen files named Heisenberg_01.pdf through Heisenberg_19.pdf in the same folder. Standard PDF GoToR links target the other volumes by relative filename. Some web viewers disable this operation. In such a viewer, use the volume and page in the index of sections. Each section code in the running head is a link to the contents of its own volume.

Read Chapters 1–4 and 10–11 for the pressure at every finite temperature. Chapters 12–13 specify which claims about the replica observations follow from each type of optimization. The recognition theorem in Chapter 27 is a criterion. It does not assert that all the tests vanish. For the scalar formula and its current range read Chapters 5–9. For comparison at a general temperature see Chapter 26.

## Overview paper

The file overview/Heisenberg_overview_v1.tex contains the entire paper, including the bibliography. From the overview directory run the following command three times to stabilize references.

~~~sh
pdflatex -no-shell-escape Heisenberg_overview_v1.tex
~~~

Place the resulting PDF beside the nineteen volumes for links between files. The printed page references and the PDF destinations in the paper correspond to the pagination of this edition. Recheck them after changes that reflow the books. Volume I contains the bibliographical notes in literature.tex and uses ref.bib for its bibliography.

## Building

The source files in this directory are the editable edition. Use Python 3.11 or newer, PyMuPDF 1.26.6, pdfLaTeX and BibTeX from a full TeX Live installation. From the directory containing this file run

~~~sh
python3 -m pip install 'PyMuPDF==1.26.6'
python3 assemble.py
python3 check.py
~~~

The first command is unnecessary if the dependency is already available. On a small machine, set the environment variable JOBS to 2 before building. The default is 6 for the individual sections. The assembler runs up to five concurrent front-matter builds and four concurrent PDF assembly jobs. Shell escape remains disabled throughout. The final PDFs are placed in build/volumes. A fresh build needs several hundred megabytes of scratch space. The interval verification programs are run separately.

- Edit chapters/01.tex through chapters/27.tex for the main argument. The common macros, front matter, bibliography and notation index are in style.tex, front.tex, ref.bib and notation.tex.
- Edit sections/ for the lettered sections. Separate compilations keep incompatible local macros out of each other's scope and preserve local numbering. The contents, subject introductions and reading order of Volumes II–XIX are specified in volumes.json. Their short section titles for navigation are in titles.json.
- The files atlas.tex and directory.tex are generated from the actual pagination. They ship with the reference pagination for a direct build of Volume I. The assembler regenerates them after changes. The volume fronts are generated from the TeX template in assemble.py and the data in volumes.json.
- Internal references use BookPlace with an address such as P221 or P221-t1.1. The suffix t directs a link to a theorem-like environment. The suffix s directs it to a section. The temporary URI in an intermediate PDF is replaced by a PDF destination during assembly. Use the bound PDFs for navigation.
- compile.py caches each successful section build by a hash of the TeX source. Remove the generated build directory to force a completely fresh build after a toolchain change. A standalone build of main.tex with pdfLaTeX and BibTeX gives an intermediate copy of Volume I.
- check.py examines the assembled PDFs, including their page counts, destinations, margins, color usage, section entry pages and contents links. The page-level report is saved as build/qa.json.


## Appendix A

The appendix text is in certificates.tex. The table of program names is in check-register.tex. The verification programs run independently of TeX and are distributed in the verification directory of the PDF edition. Their output is unnecessary for typesetting.

The proofs in the book use standard background results in analysis, probability and operator theory. External results retain their stated hypotheses and citations.
