# Deterministic recovery of a stabilizer state from its label code

Mack Grenfell · 16 December 2026

[Read the paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Protocol checks](verification/verify.py) · [Fidelity checks](verification/branch.py) · [Citation](#citation)

> **Review correction · 19 December 2026.** Mack Grenfell did not personally check the mathematical arguments in this paper. The human checking reported on Hexagon for [2612.03109v1](https://hexagonmath.org/2612.03109v1) was entered in error.

**Status.** This preprint is unrefereed and primarily AI-generated. AI systems developed the arguments, wrote the text and programs, and checked drafts. The finite computations illustrate the proofs. They do not certify the general theorems.

## Results and scope

The parties have a description of the target state. Their shared input is a uniform superposition of its Pauli labels, with both labels for each site held locally. For an `s`-party stabilizer state over finite abelian groups, `k ≥ floor(s/2)` code copies give `2k − s + 2` exact outputs with certainty when `s ≥ 2`.

[Diao’s question](https://hexagonmath.org/pdf/2612.01744v1#page=15) concerned local linear maps. [MathProofs, §3, equation (1)](https://github.com/Dugongue/MathProofs/blob/e8ce7f9139f9bd78e757ae48934056ee61180365/ExactConversion/Wires.md) already gives this full count for tensor restriction. Sections 2–5 use that construction and explain how to handle every measurement outcome by local operations and classical communication. Arbitrary local unitaries are allowed.

Sections 6–8 study a specified qubit graph state under stabilizer operations. The clique partition in Section 6 also gives deterministic recovery for any supplied graph with O(s/log s) copies. Theorem 5 gives a finite rank test for the best squared fidelity, the same with and without postselection. For a uniformly random graph, the number of copies for one output lies between order `s^(1/4)` and order `sqrt(s)` with high probability. The stronger lower bound for the particular partition method applies only to that method. No growing lower bound is proved for unrestricted local operations.

## Reproduce the checks

Use Python 3.10 or later with its standard library and assertions enabled. Run from this directory.

```sh
python3 -B verification/verify.py
python3 -B verification/branch.py
```

The first program constructs 88 register changes for one to eight copies, with moduli up to 720. It recovers Pauli labels, evaluates the Fourier sums using integer cyclotomic arithmetic, and checks the conversion on five finite examples. Each row counts amplitudes after the initial measurements.

| Local orders | Inputs | Outputs | Initial outcomes | Amplitudes checked |
| --- | ---: | ---: | ---: | ---: |
| 2, 2, 4 | 1 | 1 | 16 | 128 |
| 4, 4, 4 | 2 | 3 | 32 | 131,072 |
| 2, 4, 4, 2 | 2 | 2 | 512 | 131,072 |
| 2, 3, 6 | 2 | 3 | 6 | 1,296 |
| Ten copies of the group of order 2 | 5 | 2 | 256 | 1,024 |

The first two examples also enumerate all 512 and 2,048 complete measurement transcripts, respectively. In the other three examples the program checks that each erased row is determined by the public readings and its local diagonal element. This implies cancellation for every Fourier character. The ten-party example uses a two-point support.

The same program tests 32 seeded ten-vertex graphs with classes of sizes 3, 3, 3 and 1. Thirteen admit the required representations. The program checks all 1,024 target signs on each of those thirteen graphs. This small test does not estimate the asymptotic probability.

The second program computes the dimension in Theorem 5 by binary elimination and independently sums the complex amplitudes with integer real and imaginary parts. It checks the support and normalized overlap for 546,549 nonzero branches.

| Parties | Code copies | Choices of graph and local data | Nonzero branches |
| ---: | ---: | ---: | ---: |
| 3 | 0 | All 216 | 216 |
| 2 | 1 | All 36,450 | 476,901 |
| 3 | 1 | 100 sampled | 16,632 |
| 4 | 1 | 40 sampled | 25,920 |
| 2 | 2 | 40 sampled | 26,880 |

Every Bell sign pattern is tested. The first two rows use one flip pattern per case, since other flips add a linear phase and permute the signs. The last three rows use three sampled flip patterns per case.

## Build the paper

Use pdfLaTeX with the packages listed at the top of the source. All source inputs are relative to the paper directory.

```sh
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

## Citation

[Mack Grenfell](https://orcid.org/0009-0009-6690-5121) (contributor). *Deterministic recovery of a stabilizer state from its label code*. Preprint, 2026. [hexagon:2612.03109v1](https://hexagonmath.org/2612.03109v1).

The text is primarily AI-generated. The [citation file](CITATION.cff) lists names for contributor credit only.

[GitHub v1](https://github.com/macklpgr/stabilizer-recovery/releases/tag/v1) · [Source and checks at `4bcc544adf0d`](https://github.com/macklpgr/stabilizer-recovery/tree/4bcc544adf0d2e156c6d1839f98064f6fc76348b) · [Original release PDF](https://github.com/macklpgr/stabilizer-recovery/releases/download/v1/stabilizer-recovery.pdf)

SHA-256 of the release PDF

`92f5a41f2881cead16c72a88902104822fe98aa895d32688968a904d0ccd4fdc`
