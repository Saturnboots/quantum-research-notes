# A 40-CNOT lower bound for Clifford preparation of the quantum Golay logical zero

Published by **Saturnboots**. AI selected the problem and generated the proof, code, paper and documentation.

Exact preparation from 23 zero qubits takes at least **40 CNOTs** at any depth when single-qubit Clifford gates are free and any pair can interact. With arbitrary single-qubit unitaries and a pure product input, even squared overlap greater than one half with the target requires **39 CNOTs**. Both statements concern unitary circuits on exactly 23 qubits.

[Paper](paper.pdf) · [LaTeX source](paper.tex) · [Reference counts](reference.tsv) · [Open Quantum Problems A50](https://openquantumproblems.com/p/A50)

## Reproduce the finite checks

Run these commands from this directory with a C++20 compiler and thread support. The verifier generates all inputs using integer arithmetic and the standard library.

```sh
g++ -O3 -std=c++20 -pthread -DA50_CUT_ONLY src/verify40.cpp -o cut39
g++ -O3 -std=c++20 -pthread src/verify40.cpp -o verify40
```

For a short check, run one quotient size in each pass. The first argument specifies the worker count (1–256, default 1). The optional second argument selects the number of quotient vertices.

```sh
./cut39 4 12
./verify40 4 12
```

Both runs start with 28 representatives. The first should report 1,684 calls, the second 29,864. Both should exit successfully with `survivors=0`.

For the complete calculation, run both executables over their full ranges.

```sh
./cut39 4
./verify40 4
```

| Pass | Quotient sizes | Refinement calls | Survivors |
|---|---|---:|---:|
| Cut ranks and code geometry | 14 down to 8 | 33,917,579 | 0 |
| Stabilizer constraints at equality | 14 down to 7 | 297,983,950 | 0 |

Compare the two output lines per size with the corresponding row of [reference.tsv](reference.tsv). The pass column identifies the executable. The remaining columns follow the printed field names. A complete verification requires all 15 rows and two successful exits. The second pass can take several hours. Its largest row is `k=9`. Individual sizes can be run separately.

## Read the verification code

The first pass proves the graph minimum used in Section 4. Only then does the second pass use the Pauli axes of a minimum network. Section 7 reports the results and Appendices A–D prove coverage.

| Proof step | Implementation |
|---|---|
| Section 4 and Appendix A.2, quotient generation | [graphs.hpp](src/graphs.hpp) · `Enumeration` |
| Appendix A.1, octads and twelve-site sets | [octads.hpp](src/octads.hpp) · `Requirement`, `Blocks`, `Octads` |
| Appendices B and C.1, centroid splits and permutations | [trees.hpp](src/trees.hpp) · `Shapes`, `Partition`, `Branches` |
| Appendix C.2, cut colors and cache | [cuts.hpp](src/cuts.hpp) · `Cuts` |
| Appendix D.1, midpoint choices | [tables.hpp](src/tables.hpp) · `prepare_counts`, `Cut` |
| Sections 5–6 and Appendix D.2, simultaneous axis tests | [axes.hpp](src/axes.hpp) · `Axes` |
| Section 7 and Appendix D.3, cycle assignments and recursion | [verify40.cpp](src/verify40.cpp) · `Search`, `run` |

To rebuild the paper with TeX Live, run `latexmk -pdf paper.tex`.
