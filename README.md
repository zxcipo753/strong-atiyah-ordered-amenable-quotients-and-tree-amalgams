# The strong Atiyah conjecture for ordered amenable quotients and tree amalgams

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026

Qian Peng is the sole corresponding author. Contact [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification script](verify.py) · [Repository](https://github.com/zxcipo753/strong-atiyah-ordered-amenable-quotients-and-tree-amalgams)

## Results and scope

The paper uses the unnormalized matrix trace for group von Neumann ranks. For a positive integer $d$, the rank bound means that every finite matrix over the complex group algebra has rank in $d^{-1}\mathbb{Z}$. When $d$ is the finite least common multiple of the orders of finite subgroups, the bound gives the strong Atiyah conjecture. Finite-subgroup averages give the sharp lower inclusion over both the complex and rational numbers.

| Where to read | Result |
| --- | --- |
| Theorem 2.2 and Corollary 2.4 | For a right-orderable amenable quotient, two finite matrices over the kernel give the global rank, including in nonsplit extensions. The construction keeps the section factors and all output rows. An integral quotient gives an explicit stopping index. |
| Theorem 3.1 and Example 3.2 | An attained maximum computes the restricted kernel dimension on a tree. Stack repeated and reverse traversals in **one joint input block per geometric edge orbit**. Transport the same space to both ends, counting its dimension once. |
| Sections 4–6 | A common parameter replaces subspaces by solutions of finite systems. The resulting inclusion test gives permanence for tree actions and applies to free quotients and graph products. |
| Theorems 7.1 and 7.2 | Test the intersections with a normal subgroup, or match local filtrations after deleting consecutive repetitions on each edge. These criteria require a common rank bound at the remaining vertices and preservation of rounding at both ends of every remaining edge. |
| Section 8 | Unequal power loops admit infinite nonamenable vertex kernels. The example identifying powers of the same element has torsion killed in every finite quotient. An independent second generator can invalidate that obstruction. |

Subgroups of additive rational vector spaces are examples of right-orderable amenable quotients. The affine example in Section 8 is nonabelian. The abstract marginal argument requires a translation-invariant dimension. The two-matrix reduction still requires ranks over the kernel group. The paper makes no general claim for arbitrary infinite edges or finite extensions.

## Run the finite checks

Run the commands below from the directory containing this README. The verifier needs only Python 3.9 or later and its standard library. It uses exact arithmetic, deterministic enumeration and fixed random seeds. It reads no data files and needs no network connection.

```sh
python3 -I -B verify.py
```

Success ends with `PASS` and exit status 0. Keep assertions enabled. The release was checked on Python 3.9.6 and 3.12.16, including with `-W error`.

| Check | Result for this release |
| --- | --- |
| Cyclic and skew intervals | 48 cases, including 36 independent Laurent rank comparisons and 12 averaging examples with clipped-output controls |
| Order and boundary | Strict boundary examples at widths 1 through 8, a weighted dimension without translation invariance, and both orders of the difference set |
| Nonsplit central extensions | Ordinary ranks 749 and 752 versus 510 and 512 after erasing the factor, giving normalized differences 3/2 and 1. The Heisenberg test gives 1 and 1/2. |
| Affine and free windows | Affine window sizes 45 and 117 with past sizes 100 and 296. The free forest has 322 independent columns on 161 levels. |
| Incidence and transport | 512 comparisons, 76 changed by erasing transport. Four traversals give joint nullity 1 and maximum 0 over the 16 split choices. |
| Rounding and restriction | 1,116 finite subspace comparisons, including 67 ties and 9 strict average inequalities, plus a double-coset test in the symmetric group on three letters |
| Local filtrations | 216 finite trees and an additional case with zero-depth vertices |
| Finite images | 223 excluded permutation pairs through degree six, 1,156 separate equal-step digit checks and a four-letter example with independent bases |

Appendix A explains the arithmetic and normalizations. The script tests finite examples and counterexamples. The proofs of the infinite-dimensional statements are in the paper.

## Check the release and rebuild the paper

[SHA256SUMS.txt](SHA256SUMS.txt) covers the six other files, including the hidden archive metadata. Check the distributed files before rebuilding.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU Coreutils, `sha256sum -c SHA256SUMS.txt` performs the same check. The paper has an embedded bibliography and a typeset diagram. It needs no separate figures or bibliography processor. To build into a separate directory with Tectonic 0.17.0, use

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1798459200 tectonic --keep-logs --outdir build main.tex
```

Tectonic can fetch missing TeX resources on first use. A populated cache permits `--only-cached`. A current TeX Live installation with XeLaTeX and the packages in the preamble also works with `latexmk -xelatex -outdir=build main.tex`. TeX resources, font versions and PDF identifiers can affect the bytes of a local rebuild.

## Citation

Use [CITATION.cff](CITATION.cff) for the versioned dataset citation. The [Zenodo metadata](.zenodo.json) records the same title, authors, version and repository.

Peiwei Wu and Qian Peng (2026). *The strong Atiyah conjecture for ordered amenable quotients and tree amalgams*. Version v1.0.0. [Manuscript and verification dataset](https://github.com/zxcipo753/strong-atiyah-ordered-amenable-quotients-and-tree-amalgams).
