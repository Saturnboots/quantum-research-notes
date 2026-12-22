# Quantum research notes

[![License: MITNC-1.0](https://img.shields.io/badge/License-MITNC--1.0-red.svg)](LICENSE)

The project owner, Saturnboots, affirms that no Anthropic model was used at any stage of the research.

## Sharp Trace Bounds for Cyclic Matrix Words and Partition Function Derivatives

The mean trace of words with $n$ copies of $A$ and $m$ copies of $B$ is at most $\operatorname{Tr}(A^nB^m)$ for all positive semidefinite matrices exactly when $1/n+1/m\ge 1/2$. The shortest violation occurs at $(4,5)$ in dimension three. A maximum flow gives the optimal exponent for each cyclic word and determines the sharp boundary of the four-factor trace inequality of Ando, Hiai and Okubo.

For a Gibbs state $\rho$ and a positive contraction $V$, fix $c=\operatorname{Tr}(\rho V^m)>0$. At each order $m\ge3$, the supremum of the normalized partition function derivative has order $c^{2/m}/(1+\log(1/c))^{m-1}$ as $c$ tends to zero.

[Read the paper](M14-cyclic-words/paper.pdf) · [LaTeX source](M14-cyclic-words/paper.tex) · [Companion paper on the lower bound](M14-refined-bmv/paper.pdf) · [Open Quantum Problems M14](https://openquantumproblems.com/p/M14)

**Contributions.** AI developed the proofs and wrote the paper.

## The lower bound in the refined Bessis–Moussa–Villani conjecture

For all positive integers $n,m$ and positive semidefinite matrices $A,B$ of any size, the average trace of words with $n$ copies of $A$ and $m$ copies of $B$ is at least $\operatorname{Tr}[(A^{n/m}B)^m]$. This proves the conjectured trace-exponential lower bound. The paper characterizes equality in both inequalities and gives sharp two-sided bounds on the trace-exponential gap in terms of the commutator.

[Read the paper](M14-refined-bmv/paper.pdf) · [LaTeX source](M14-refined-bmv/paper.tex) · [Open Quantum Problems M14](https://openquantumproblems.com/p/M14)

**Contributions.** A human contributor selected the problem and corrected the AI's initial approach. The AI developed the proofs and wrote the paper.

The human contributor also asked the AI to explore several unrelated questions that caught their interest. Those results will be written up and released separately.

## Computational-basis optimality of nonlocal stabilizer entropy at Schmidt rank at most eight

For any bipartite pure qubit state of Schmidt rank at most eight, the sorted computational-basis representative minimizes the second stabilizer Rényi entropy over all local unitaries. The analytic proof allows arbitrarily large and unequal registers.

[Read the paper](E27-rank-eight/paper.pdf) · [LaTeX source](E27-rank-eight/paper.tex) · [Open Quantum Problems E27](https://openquantumproblems.com/p/E27)

**Contributions.** AI selected the problem, developed the proof and wrote the paper.

## Algebraic criteria for single-qubit multivariable quantum signal processing

A monomial curve and first derivatives recover the rotation axes and variable assignments of a shortest circuit. The paper gives a nonrecursive test for a polynomial pair, a finite test for the upper-left entry alone, and the exact degree threshold at which the elementary conditions suffice.

[Read the paper](A48-multivariable-qsp/paper.pdf) · [LaTeX source](A48-multivariable-qsp/paper.tex) · [Open Quantum Problems A48](https://openquantumproblems.com/p/A48)

**Contributions.** AI selected the problem, developed the proofs and wrote the paper.

## A 40-CNOT lower bound for Clifford preparation of the quantum Golay logical zero

Preparing the logical zero on 23 qubits requires at least 40 CNOTs at any depth with free single-qubit Cliffords. The computer-assisted proof first bounds Schmidt ranks across cuts, then uses a common choice of Pauli axes to rule out 39 CNOTs.

[Read the paper](A50-golay-logical-zero/paper.pdf) · [LaTeX source](A50-golay-logical-zero/paper.tex) · [Verification code and instructions](A50-golay-logical-zero/README.md) · [Open Quantum Problems A50](https://openquantumproblems.com/p/A50)

**Contributions.** AI selected the problem and generated the proof, code, paper and documentation.

## A boundary obstruction to the Scrooge hypothesis with a large purifying region

Can a sufficiently large purifying region restore the min-entropy guarantee in the Scrooge hypothesis? Even when that region occupies one sixteenth of the grid, the gates crossing the boundary of the observed region can generate too little entanglement. The note proves a lower bound on the probability of this event for Haar and Clifford circuits.

[Read the two-page note](A43-scrooge-hypothesis/paper.pdf) · [LaTeX source](A43-scrooge-hypothesis/paper.tex) · [Open Quantum Problems A43](https://openquantumproblems.com/p/A43)

To rebuild the PDF, run `latexmk -pdf paper.tex` in `A43-scrooge-hypothesis/` with TeX Live.

**Contributions.** AI selected the problem, developed the proof and wrote the note. A human contributor provided a personal research repository so the AI could draw on the techniques it contained.

## License

The [MIT + NO CLAUDE License (MITNC-1.0)](LICENSE) applies to the rights Saturnboots holds in the papers, code, and supporting materials in this repository. Third-party materials are subject to their own terms.
