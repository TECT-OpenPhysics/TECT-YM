# Reproducing the public checks

## Python

From the repository root, run all three commands. They were tested with
CPython 3.12.9. The scripts use the standard library, write no result
files and exit unsuccessfully on an inconsistency.

```sh
python -B checks/historical_examples.py
python -B checks/wilson_audit.py
python -B checks/even_plaquette.py
```

The first script runs six groups of small examples, in the order of
the [historical notes](../HISTORY.md). Look for PASS on heat, blocking,
symmetry, twist, bands and directions. These examples test formulas
and counterexamples. The proofs of the general statements are analytic.

The second script computes its results before reading
[expected.json](expected.json). It compares the resulting object to
that reference. It should print

```text
PASS 3728 checks, 16 coupling words, 580 coefficients, 2560 hull endpoints
Worst words: KGKK, KKGK
Large-size squared factor: 2433600/2433601
```

| Function | Object being tested |
| --- | --- |
| `audit_secant`, `replay_tangent` | Five density caps, two endpoints each, polynomial signs and rational enclosures of logarithms |
| `caps`, `bounds` | Four adjacent layer labels and the exclusion of immediate returns |
| `conditioned_geometry` | Small periodic cuts and sample quaternion identities |
| `scalar_chain` | Constants from the weighted conditional update to the one-step estimate |
| `law_tests` | Positive four-state examples for 31 words, including a wrong backward index, a dropped denominator and a stationary substitution |

The check count refers to named tests in this script. It does not count
each branch of the enumeration. The four-state examples test message
algebra and cannot stand in for integration over continuous links.
The large-size squared factor is one part of the symbolic maximum
in the [theorem](../notes/wilson-sewing.md).

The third script checks the [centered path estimate](../notes/even-plaquette.md).
It prints JSON to standard output. The lower enclosure for the weighted
margin is `41/60000`. The upper enclosure for the prefactor is
`1352000000/535501`, below 2600. The fourth and eighth powers in
the exterior moment sum have coefficients `3/256` and `1/256`
before the common factor and the additional nonnegative variance.

It also enumerates periodic faces for sizes one through six, checks
256 quaternion orientation cases, tests multilinear temporal identities
and multiplies back a 19-row comparison inverse column. The separate
four-state calculation tests the total covariance identity only.
No finite example proves the uniform tilted-sphere inequalities,
the Perron limit, the resolvent argument or the perturbation remainder.
These require mathematical review.

## Lean

The [Lean source](WilsonSewingAudit.lean) imports Mathlib only. The
tested combination is Lean **4.32.1** and Mathlib revision
`520045ab14e26149ee970e2e617ca04b09bde5d6`. Use an external
Mathlib checkout at that revision with its toolchain and dependencies
prepared. For example, from the public repository root in a POSIX shell
with Git and elan available, the following uses a new sibling directory.

```sh
proof="$PWD/checks/WilsonSewingAudit.lean"
git clone https://github.com/leanprover-community/mathlib4.git ../mathlib4-tect-ym
cd ../mathlib4-tect-ym
git checkout --detach 520045ab14e26149ee970e2e617ca04b09bde5d6
lake exe cache get
lake env lean "$proof"
```

With a prepared checkout, only the final command and an absolute
path to the proof are needed. Successful elaboration returns exit code
zero. To inspect the axioms of all six declarations from that checkout,

```sh
{ cat "$proof"
  for name in row_square scan_gradient finite_bootstrap lifted translated_cut cross_score
  do
    echo "#print axioms TectYM.WilsonSewingAudit.$name"
  done
} | lake env lean --stdin
```

The expected list for each declaration is
`[propext, Classical.choice, Quot.sound]`. They establish a weighted
row inequality, a finite scan estimate and four scalar implications.
The conditional gradient inequality, spectral facts, compactness and
measure-theoretic reductions in the [audit](../notes/variance-audit.md)
remain analytic inputs.

[Back to TECT-YM](../README.md)
