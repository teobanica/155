# Commuting families of Hadamard matrices 7: noncommutative entries

**T. Banica and S. Pineda Montoya** (2026)

[Paper (PDF, 50 pages)](155.pdf) · [LaTeX source](155.tex) · [Code and reference files](code155/)

[Hexagon 2612.11671](https://hexagonmath.org/2612.11671v1) · [Zenodo 10.5281/zenodo.25772837](https://doi.org/10.5281/zenodo.25772837)

## When does the quantum action detect a change of basis?

In the order 9 example we insert two unitary matrices into a Fourier product. The associated quantum permutation action has the same fixed spaces through tensor degree 5 whether the two matrices use the same diagonalizing basis or different ones. The first difference occurs in [degree 6](155.pdf#page=32).

| Tensor degree | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coincident bases | 1 | 5 | 29 | 181 | 1,181 | 7,949 |
| Distinct bases | 1 | 5 | 29 | 181 | 1,181 | 7,941 |

In the signed table model, take a commuting $C^1$ family of type III with side $m$ and $d\times d$ unitary entries, where $m,d\ge 2$. If one table generates $M_d(\mathbb C)$, the [sharp dimension bound](155.pdf#page=11) is $d\binom{m}{2}+d+m-1$. We describe the connected families attaining it.

## Reproducing the calculations

Use Python 3.10 or later with NumPy for the first program. Keep Python assertions enabled. The directory called `code7-5-7` in the paper is [code155/](code155/) here.

If needed, install NumPy in your Python environment with `python3 -m pip install numpy`.

Start in the repository root. The loop compares each run with its reference file and writes new output to `.out` files. A successful comparison produces no differences.

```sh
cd code155
for name in operators words walks signs
do
    python3 -B "$name.py" > "$name.out" || exit 1
    diff -u "$name.txt" "$name.out" || exit 1
done
```

[operators.py](code155/operators.py) uses NumPy for the matrix tests, with absolute tolerance $2\cdot10^{-12}$. The other three programs use only the standard library. [words.py](code155/words.py) produces the two rows above, [walks.py](code155/walks.py) recovers the loss of eight dimensions by counting paths, and [signs.py](code155/signs.py) treats the finite sign examples.

## Building the paper

Run `pdflatex 155.tex` three times from the repository root to resolve the contents and cross-references. The [computational section](155.pdf#page=49) describes how the programs relate to the proofs.
