# Changes in version 3.0.1

Released on 13 December 2026.

## A correction to the tile generator

Section 4.3 and `material.py` now use the same rule for opcode 10. On a full list, the gate returns zero if the radius-12 cube contains both terminal and active symbols. This applies whichever mode occurs at the centre. A mode change outside that cube does not affect the header.

In version 3.0.0 the program returned a terminal header as soon as it saw a terminal centre. A mixed list cannot pass the primary patch test, but it can occur on an auxiliary wire inside a locally legal letter. The correction therefore matters for the alphabet. The window matrix and the tuned energies are defined from the alphabet in Section 4. Theorem A and its proof are unchanged.

## Reproducing the distinction

The new `headers` entry in `cases.json` covers 58 cases. They include a reduced example with a mixed list on wire 53. At offsets (53, 54, 1801), both direct testing and circuit simulation accept a zero output and reject the terminal header. The 14 earlier case digests are unchanged.

Appendix A.1 separates the finite comparisons from the proofs for arbitrary sizes. It also explains the size limits of the Python constructor and how to query individual instructions without building the full list.

## Which bath is fixed

The abstract now distinguishes the rate-floor hypothesis in the impossibility result for commuting Pauli checks from the specified Davies–Metropolis bath in the storage construction. Theorem A also covers Gibbs-preserving Markovian dynamics with the uniform local bounds stated there.
