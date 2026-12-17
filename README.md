# Lower bounds for six-gluon NMHV straight-line programs

[Physics Commons PC-90115](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90115) · [Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108) · [Paper](article.pdf) · [LaTeX source](article.tex)

**Each tier needs at least ten charged multiplications or divisions and at least six additions or subtractions.** These bounds apply to every rational straight-line program that computes the required amplitudes at generic physical inputs. The disjoint total therefore requires at least 20 charged multiplications or divisions and 32 arithmetic operations overall.

| Task | Proved lower bound | Published comparison circuit |
| --- | ---: | ---: |
| Alternating sector 135 | (10, 16) | (41, 64) |
| Joint sectors 123 and 124 | (10, 16) | (48, 62) |
| Disjoint sum | **(20, 32)** | (89, 126) |

The two entries in a pair are `(mul_div, total)`, ordered lexicographically. The lower inequalities also hold separately for each coordinate. The two programs are charged separately. The joint program may share intermediates between its two outputs. The exact minima remain open.

## Check the result

Run from the root with Python 3.10 or later and a C++17 compiler.

```sh
python3 -IBS verify.py
```

The run is offline. It needs no Python packages. Set `CXX` to a compiler executable if `c++` is unavailable. The driver builds in a temporary directory, stops on any failed check and prints the [recorded results](check_output.txt). A typical local run took about half a minute with Python 3.12 and Apple Clang 17. To check the archive contents separately, run `shasum -a 256 -c SHA256SUMS`.

The [paper](article.pdf) and the finite calculations together give the proof. The code checks the stated witnesses. It does not formalize the geometric arguments. The benchmark's `src.check` scores positive circuit submissions. There is no official automatic verdict for the lower-bound alternative.

## How the proof works

1. **Products and quotients.** Allow affine combinations for free. Each gate costs at most one linear condition to make its output affine on a line of physical inputs. The pole factors must divide a common denominator of the circuit, even on special lines where evaluating the amplitude alone would hide some poles. For the joint tier, eliminate the last gate and compare Taylor coefficients. For the alternating tier, classify 13,311 degree patterns and test the remaining seven-pole cases by residues. Sections 3–5 explain the specialization and why the calculations cover directions over extension fields.
2. **Sums and differences.** Allow unlimited products, quotients and rational scalings. If five additions sufficed, logarithmic differentials of the first four would give a nonzero four-form with four independent annihilators. The last addition forces this form to vanish tangentially on the zeros or on the poles of an amplitude. Exact linear algebra excludes both options. Sections 6–7 explain why it suffices to reduce those necessary conditions modulo 101. Neither argument reduces the unknown program itself modulo a prime.

The main computations are in [directions.py](submission/directions.py), [expressions.py](submission/expressions.py) and [additions.cpp](submission/additions.cpp) with its four headers. The two certificates can also be run separately.

```sh
python3 -IBS submission/directions.py
work=$(mktemp -d)
c++ -O3 -std=c++17 submission/additions.cpp -o "$work/additions"
"$work/additions"
```

## Audits

- [Explicit spinors](audit/lines.py) reproduce the bracket lines and all three benchmark outputs in 6,072 regular field cases. Truncated series check the first five coefficients in all 944 test directions.
- [Integer checks](audit/six_space.py) cover a simpler family of 72 lines, including 7,560 root assignments. [Rational comparisons](audit/oracle.py) use 26 regular arguments on each such line and 256 further regular samples. The pinned source files are checked by SHA-256 before use.
- [Interpolation](audit/tangents.py) checks all 216,200 field entries of the 1,530 tangent matrices produced by [the C++ derivative implementation](audit/tangents.cpp).

The [research log](log.md) and [redacted trajectory](trace/README.md) include exploratory attempts and corrections. Only the files read by `verify.py` are needed for the finite checks.

## Prior results and sources

- Demetrio Belenky proposed [the seven-opcode benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/1108). The pinned [benchmark](https://github.com/radiatus-generis/six-gluon-amplitude-slp/tree/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d) supplies the [amplitude formulas](https://github.com/radiatus-generis/six-gluon-amplitude-slp/blob/d9de6e4b5b86f9752d3da2d39a85850bb1c0368d/src/oracle.py#L358-L418), the cost model and the joint circuit.
- Qingyun Qian's [issue #1686](https://github.com/OpenRSI-Foundation/physics-commons/issues/1686) and [derivation](https://github.com/QingyunQian/OpenProblemHunter/blob/afd2682799fd63c5a4dfd780b62f82598a8dcd84/problems/PC-090115-six-gluon-slp/README.md) lowered the alternating score to (41, 65).
- Xinglang Zhang and Zhiqing Cui's [issue #1710](https://github.com/OpenRSI-Foundation/physics-commons/issues/1710) and [proof](https://github.com/DelicateNorman/pc-90115/blob/96d07aa199a6c6703904e7408baf28463b480fbf/proof.md) reached (41, 64) and proved lower bounds for a restricted channel synthesis problem. Here the bounds concern the full amplitudes with arbitrary intermediate cancellations and sharing.
- The Stacks Project supplies the standard facts on [projective intersections](https://stacks.math.columbia.edu/tag/0B2N), [valuation rings](https://stacks.math.columbia.edu/tag/00I8) and [tangent dimensions](https://stacks.math.columbia.edu/tag/0C2G).

[Comparison runs](audit/upper_bounds.txt) give the official checker output for the three published programs only. To repeat them, place the pinned benchmark, Qian's problem directory and Zhang and Cui's repository in sibling folders named `task`, `qian` and `zhang`. Run the three recorded commands from `task`. The checker samples fresh primes, so the exact test inputs vary.

## Attribution

Numaro.tech, 2026. OpenAI Codex (GPT-6) assisted with the research, implementation, checks and writing. [Licenses and attribution](LICENSE.md) cover the original material and the unchanged reference files.
