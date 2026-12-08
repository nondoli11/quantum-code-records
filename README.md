# quantum-code-records

70 pure binary qubit stabilizer codes `[[n, k, d]]_2` (`38 <= n <= 125`, `6 <= d <= 13`) improving lower bounds in Markus Grassl's `codetables.de` table as checked live on 2026-12-08.

Under standard propagation rules up to length `n <= 130`, these 70 pure codes strictly improve `207` cells of the live `codetables.de` table (highest affected length `n = 126`, including `26` cells with `n = 1 (mod 10)`). Every improved cell was queried individually at `https://www.codetables.de/QECC/QECC.php?q=4&n=<n>&k=<k>` on 2026-12-08 and satisfies `d_lb_live < d_new <= d_ub_live`.

## Comparison with 2026 preprints and public releases

All `207` live-improved cells were cross-checked against 2026 arXiv preprints and public GitHub/Zenodo releases reporting binary qubit stabilizer code improvements not yet merged into `codetables.de`:

- Marin Girard, `arXiv:2611.08744v2` (`raised_entries.csv`, 1,873 raised table entries)
- Lu, Xu, Yang, Fu, `arXiv:2610.36700v1` (certified qubit codes and propagated bounds)
- Lu et al., `arXiv:2607.12242v3` (binary `q = 2` codes and propagated bounds)
- Hashimoto, Zenodo `10.5281/zenodo.24513985` / `ramuza0113-sketch/qecc-codetables-2026` (Nov 2026) and `unitaryfoundation/qldpc-challenge` PR #7494 (Dec 2026)
- Hugo Polloli, `Hugo-Polloli/codetables-records-2026` (Dec 2026)
- `arhancanli/quantavane-records` (`records.csv`, parameter claims submitted Oct 2026; certificates not public)

This splits the `207` cells in `IMPROVEMENTS.csv` into two disjoint sets:

- **Set A (`153` cells, `63` direct codes):** strictly above live `codetables.de` and not matched or implied by any of the checked 2026 sources listed above (under extension, subcode, and pure puncturing).
- **Set B (`54` cells, `7` direct codes):** strictly above live `codetables.de`, but also matched or implied by one or more of the checked 2026 sources. The 7 direct codes in Set B are `[[55, 33, 6]]_2` (Hashimoto 2026, `qldpc-challenge`, Quantavane claim), `[[57, 9, 12]]_2`, `[[60, 14, 11]]_2`, `[[60, 16, 11]]_2`, and `[[60, 20, 10]]_2` (`arXiv:2610.36700v1`), `[[61, 25, 9]]_2` (`arXiv:2607.12242v3`), and `[[61, 33, 7]]_2` (Polloli 2026). Among propagated Set B cells, `(75, 39)` is matched by Hashimoto / `qldpc-challenge`, `(59, 36)` is implied by Quantavane's `[[59, 37, 6]]` parameter claim (without a public certificate), and on `(60, 13)` our propagated bound is `11` while `arXiv:2610.36700v1` achieves `12`.

This comparison reflects only the public sources located and checked as of 2026-12-08 and cannot exclude unpublished, removed, or unindexed constructions.

## Conventions and file format

Each certificate `codes/qecc_<n>_<k>_<d>.json` specifies a Hermitian self-orthogonal `GF(4)`-linear code of length `n` and `GF(4)`-dimension `(n - k) / 2`, corresponding to an `[[n, k, d]]_2` binary stabilizer code with `n - k` binary parity-check rows.

Field and Pauli conventions:

- `GF(4) = GF(2)[w] / (w^2 + w + 1)`, with elements written as `x + z*w` (`x, z in GF(2)`): `0 <-> I`, `1 <-> X`, `w <-> Z`, `w^2 = 1 + w <-> Y`.
- Multiplication by `w` maps `(x, z)` to `(z, x ^ z)`.
- Binary vectors in `H_X_hex`, `H_Z_hex`, `witness_x_hex`, and `witness_z_hex` are hexadecimal bitmasks where bit `q` (`0 <= q < n`) corresponds to qubit `q`.
- `generators_gf4` lists `ngen` generators (`1` or `2`), each given as `m` block polynomials `"x_hex:z_hex"` of degree `< L` in `GF(4)[x] / (x^L - lambda)`, where `lambda = 1` when `consta = 0` (cyclic) and `lambda = w` when `consta = 1` (`w`-constacyclic).
- Block qubits occupy indices `0 .. m*L - 1` (`m` blocks of length `L`, `m*L + e = n`). For bordered codes (`consta = 0`), the first generator carries border entry `X` (value `1` in `GF(4)`) at index `m*L` (for `e = 1`, fixed by the shift automorphism `T`) or alternating between `m*L` and `m*L + 1` on shift step `s` (for `e = 2` with even `L`, where `T` swaps the two border qubits).

## Propagation rules

`IMPROVEMENTS.csv` records all `207` cells (`n <= 130`) derived from the 70 pure direct codes using Calderbank-Rains-Shor-Sloane Theorem 6:

1. Pure puncturing: a pure `[[n, k, d]]_2` code (`d >= 2`, `n - k >= 2`) gives a pure `[[n - 1, k + 1, d - 1]]_2` code.
2. Subcode: a pure `[[n, k, d]]_2` code (`k >= 1`) gives a pure `[[n, k - 1, d]]_2` code (and any `[[n, k, d]]_2` code with `k >= 2` gives `[[n, k - 1, d]]_2`).
3. Extension: any `[[n, k, d]]_2` code with `k >= 1` gives an (impure) `[[n + 1, k, d]]_2` code.

## Method and distance certification

Candidates were searched over Hermitian self-orthogonal `GF(4)`-linear quasi-cyclic, `w`-constacyclic quasi-twisted, and bordered quasi-cyclic codes, pre-filtered by `GF(4)` information-set decoding (ISD), and then certified to exact minimum distance `d`:

- Lower bound (`d_pure >= d`): exact shift-quotient meet-in-the-middle search over `S^perp` (combining the shift automorphism `T(S) = S` and `GF(4)`-linearity `w*S = S` to fix a canonical anchor qubit with scalar 1), verifying zero nonzero elements of `S^perp` of weight `<= d - 1` (so every code is pure with `0` degenerate hits). Two codes (`[[40, 8, 9]]_2` and `[[44, 4, 11]]_2`) were also proved by exact Brouwer-Zimmermann enumeration.
- Upper bound (`d_min <= d`): each JSON includes an explicit weight-`d` logical Pauli operator `(witness_x_hex, witness_z_hex)` commuting with all stabilizers and lying outside `S`.
- Independent zero-symmetry cross-checks: `22` of the 70 codes (`zero_sym_crosscheck: true`) were independently proved to full distance `d` by a pure-binary CPU meet-in-the-middle verifier operating only on `[H_X | H_Z]`, without assuming cyclic shift symmetry or `GF(4)`-linearity.

## Verification

Run the zero-dependency Python 3 standard-library verifier:

```sh
python3 verify.py codes/
```

For each of the 70 JSON files, `verify.py` independently checks:

1. Matrix dimensions `len(H_X_hex) == len(H_Z_hex) == n - k` and bit bounds `< 2^n`.
2. Symplectic commutativity `H_X H_Z^T + H_Z H_X^T = 0 (mod 2)`.
3. Exact `GF(2)` rank `rank([H_X | H_Z]) == n - k`.
4. Explicit `GF(4)`-linearity: `(z, x ^ z)` lies in `rowspace_GF2(H)` for every row `(x, z)`.
5. Exact shift automorphism `T(S) = S` (cyclic or `w`-constacyclic on the `m` blocks, fixing the border qubit for `e = 1` and swapping the two border qubits for `e = 2`).
6. Consistency between `generators_gf4` and `[H_X | H_Z]` by rebuilding the stabilizer span from the generator polynomials.
7. Explicit weight-`d` logical witness: exact weight `d`, commutes with every stabilizer row, and lies outside `rowspace_GF2(H)`.

Checksums for all repository files are in `SHA256SUMS`:

```sh
sha256sum -c SHA256SUMS
```

## Direct codes (70 pure codes, checked live 2026-12-08)

| Code | Live `codetables.de` | 2026 status | Structure (`m, L, e, consta, ngen`) | Prover | Zero-sym CPU | File |
| --- | --- | --- | --- | --- | --- | --- |
| `[[38, 14, 7]]_2` | `[6, 9]` | Set A | `m=3, L=12, e=2, c=0, ng=1` | MITM | yes | [`qecc_38_14_7.json`](codes/qecc_38_14_7.json) |
| `[[40, 8, 9]]_2` | `[8, 12]` | Set A | `m=4, L=10, e=0, c=0, ng=2` | BZ + MITM | no | [`qecc_40_8_9.json`](codes/qecc_40_8_9.json) |
| `[[41, 9, 9]]_2` | `[8, 12]` | Set A | `m=4, L=10, e=1, c=0, ng=2` | MITM | yes | [`qecc_41_9_9.json`](codes/qecc_41_9_9.json) |
| `[[44, 4, 11]]_2` | `[10, 14]` | Set A | `m=2, L=22, e=0, c=0, ng=1` | BZ + MITM | yes | [`qecc_44_4_11.json`](codes/qecc_44_4_11.json) |
| `[[44, 12, 9]]_2` | `[8, 12]` | Set A | `m=4, L=11, e=0, c=1, ng=2` | MITM | yes | [`qecc_44_12_9.json`](codes/qecc_44_12_9.json) |
| `[[48, 4, 12]]_2` | `[11, 16]` | Set A | `m=2, L=24, e=0, c=0, ng=1` | MITM | no | [`qecc_48_4_12.json`](codes/qecc_48_4_12.json) |
| `[[48, 14, 9]]_2` | `[8, 12]` | Set A | `m=4, L=12, e=0, c=0, ng=2` | MITM | no | [`qecc_48_14_9.json`](codes/qecc_48_14_9.json) |
| `[[49, 5, 12]]_2` | `[11, 16]` | Set A | `m=2, L=24, e=1, c=0, ng=1` | MITM | no | [`qecc_49_5_12.json`](codes/qecc_49_5_12.json) |
| `[[49, 19, 8]]_2` | `[7, 11]` | Set A | `m=3, L=16, e=1, c=0, ng=1` | MITM | yes | [`qecc_49_19_8.json`](codes/qecc_49_19_8.json) |
| `[[50, 12, 10]]_2` | `[9, 14]` | Set A | `m=5, L=10, e=0, c=0, ng=2` | MITM | no | [`qecc_50_12_10.json`](codes/qecc_50_12_10.json) |
| `[[54, 20, 9]]_2` | `[8, 12]` | Set A | `m=3, L=18, e=0, c=0, ng=1` | MITM | yes | [`qecc_54_20_9.json`](codes/qecc_54_20_9.json) |
| `[[55, 33, 6]]_2` | `[5, 8]` | Set B (Hashimoto2026; qldpc-challenge; Quantavane) | `m=5, L=11, e=0, c=1, ng=1` | MITM | yes | [`qecc_55_33_6.json`](codes/qecc_55_33_6.json) |
| `[[56, 10, 12]]_2` | `[11, 17]` | Set A | `m=2, L=28, e=0, c=1, ng=1` | MITM | yes | [`qecc_56_10_12.json`](codes/qecc_56_10_12.json) |
| `[[56, 12, 11]]_2` | `[10, 16]` | Set A | `m=2, L=28, e=0, c=1, ng=1` | MITM | yes | [`qecc_56_12_11.json`](codes/qecc_56_12_11.json) |
| `[[56, 30, 7]]_2` | `[6, 9]` | Set A | `m=4, L=14, e=0, c=1, ng=1` | MITM | no | [`qecc_56_30_7.json`](codes/qecc_56_30_7.json) |
| `[[57, 9, 12]]_2` | `[11, 17]` | Set B (arXiv:2610.36700v1(d>=12)) | `m=2, L=28, e=1, c=0, ng=1` | MITM | yes | [`qecc_57_9_12.json`](codes/qecc_57_9_12.json) |
| `[[57, 21, 9]]_2` | `[8, 13]` | Set A | `m=3, L=19, e=0, c=1, ng=1` | MITM | yes | [`qecc_57_21_9.json`](codes/qecc_57_21_9.json) |
| `[[58, 36, 6]]_2` | `[5, 8]` | Set A | `m=4, L=14, e=2, c=0, ng=1` | MITM | yes | [`qecc_58_36_6.json`](codes/qecc_58_36_6.json) |
| `[[60, 14, 11]]_2` | `[10, 17]` | Set B (arXiv:2610.36700v1(d>=11)) | `m=2, L=30, e=0, c=0, ng=1` | MITM | yes | [`qecc_60_14_11.json`](codes/qecc_60_14_11.json) |
| `[[60, 16, 11]]_2` | `[10, 16]` | Set B (arXiv:2610.36700v1(d>=11)) | `m=2, L=30, e=0, c=0, ng=1` | MITM | yes | [`qecc_60_16_11.json`](codes/qecc_60_16_11.json) |
| `[[60, 20, 10]]_2` | `[9, 14]` | Set B (arXiv:2610.36700v1(d>=10)) | `m=3, L=20, e=0, c=1, ng=1` | MITM | yes | [`qecc_60_20_10.json`](codes/qecc_60_20_10.json) |
| `[[61, 21, 10]]_2` | `[9, 14]` | Set A | `m=3, L=20, e=1, c=0, ng=1` | MITM | no | [`qecc_61_21_10.json`](codes/qecc_61_21_10.json) |
| `[[61, 25, 9]]_2` | `[8, 13]` | Set B (arXiv:2607.12242v3(d>=9)) | `m=3, L=20, e=1, c=0, ng=1` | MITM | no | [`qecc_61_25_9.json`](codes/qecc_61_25_9.json) |
| `[[61, 33, 7]]_2` | `[6, 10]` | Set B (Polloli2026-12-06) | `m=4, L=15, e=1, c=0, ng=1` | MITM | no | [`qecc_61_33_7.json`](codes/qecc_61_33_7.json) |
| `[[62, 10, 13]]_2` | `[12, 19]` | Set A | `m=2, L=31, e=0, c=1, ng=1` | MITM | no | [`qecc_62_10_13.json`](codes/qecc_62_10_13.json) |
| `[[62, 26, 9]]_2` | `[8, 13]` | Set A | `m=3, L=20, e=2, c=0, ng=1` | MITM | no | [`qecc_62_26_9.json`](codes/qecc_62_26_9.json) |
| `[[69, 19, 12]]_2` | `[11, 18]` | Set A | `m=4, L=17, e=1, c=0, ng=2` | MITM | no | [`qecc_69_19_12.json`](codes/qecc_69_19_12.json) |
| `[[69, 47, 6]]_2` | `[5, 7]` | Set A | `m=3, L=23, e=0, c=1, ng=1` | MITM | no | [`qecc_69_47_6.json`](codes/qecc_69_47_6.json) |
| `[[70, 24, 11]]_2` | `[10, 16]` | Set A | `m=3, L=23, e=1, c=0, ng=1` | MITM | no | [`qecc_70_24_11.json`](codes/qecc_70_24_11.json) |
| `[[72, 26, 11]]_2` | `[10, 16]` | Set A | `m=3, L=24, e=0, c=0, ng=1` | MITM | no | [`qecc_72_26_11.json`](codes/qecc_72_26_11.json) |
| `[[73, 25, 11]]_2` | `[10, 17]` | Set A | `m=3, L=24, e=1, c=0, ng=1` | MITM | no | [`qecc_73_25_11.json`](codes/qecc_73_25_11.json) |
| `[[73, 39, 8]]_2` | `[7, 11]` | Set A | `m=4, L=18, e=1, c=0, ng=1` | MITM | no | [`qecc_73_39_8.json`](codes/qecc_73_39_8.json) |
| `[[74, 26, 11]]_2` | `[10, 17]` | Set A | `m=3, L=24, e=2, c=0, ng=1` | MITM | no | [`qecc_74_26_11.json`](codes/qecc_74_26_11.json) |
| `[[74, 40, 8]]_2` | `[7, 11]` | Set A | `m=4, L=18, e=2, c=0, ng=1` | MITM | no | [`qecc_74_40_8.json`](codes/qecc_74_40_8.json) |
| `[[75, 29, 11]]_2` | `[10, 16]` | Set A | `m=3, L=25, e=0, c=1, ng=1` | MITM | no | [`qecc_75_29_11.json`](codes/qecc_75_29_11.json) |
| `[[76, 38, 9]]_2` | `[8, 13]` | Set A | `m=4, L=19, e=0, c=1, ng=1` | MITM | no | [`qecc_76_38_9.json`](codes/qecc_76_38_9.json) |
| `[[77, 39, 9]]_2` | `[8, 13]` | Set A | `m=4, L=19, e=1, c=0, ng=1` | MITM | no | [`qecc_77_39_9.json`](codes/qecc_77_39_9.json) |
| `[[78, 36, 10]]_2` | `[9, 14]` | Set A | `m=2, L=39, e=0, c=1, ng=1` | MITM | no | [`qecc_78_36_10.json`](codes/qecc_78_36_10.json) |
| `[[80, 46, 8]]_2` | `[7, 11]` | Set A | `m=4, L=20, e=0, c=0, ng=1` | MITM | no | [`qecc_80_46_8.json`](codes/qecc_80_46_8.json) |
| `[[84, 44, 9]]_2` | `[8, 13]` | Set A | `m=4, L=21, e=0, c=0, ng=1` | MITM | no | [`qecc_84_44_9.json`](codes/qecc_84_44_9.json) |
| `[[88, 48, 9]]_2` | `[8, 13]` | Set A | `m=4, L=22, e=0, c=1, ng=1` | MITM | no | [`qecc_88_48_9.json`](codes/qecc_88_48_9.json) |
| `[[88, 58, 7]]_2` | `[6, 10]` | Set A | `m=3, L=29, e=1, c=0, ng=1` | MITM | yes | [`qecc_88_58_7.json`](codes/qecc_88_58_7.json) |
| `[[93, 53, 9]]_2` | `[8, 13]` | Set A | `m=3, L=31, e=0, c=0, ng=1` | MITM | no | [`qecc_93_53_9.json`](codes/qecc_93_53_9.json) |
| `[[95, 59, 8]]_2` | `[7, 12]` | Set A | `m=5, L=19, e=0, c=0, ng=1` | MITM | no | [`qecc_95_59_8.json`](codes/qecc_95_59_8.json) |
| `[[96, 54, 9]]_2` | `[8, 14]` | Set A | `m=4, L=24, e=0, c=0, ng=1` | MITM | no | [`qecc_96_54_9.json`](codes/qecc_96_54_9.json) |
| `[[99, 55, 9]]_2` | `[8, 14]` | Set A | `m=3, L=33, e=0, c=0, ng=1` | MITM | no | [`qecc_99_55_9.json`](codes/qecc_99_55_9.json) |
| `[[99, 57, 9]]_2` | `[8, 14]` | Set A | `m=3, L=33, e=0, c=0, ng=1` | MITM | no | [`qecc_99_57_9.json`](codes/qecc_99_57_9.json) |
| `[[100, 58, 9]]_2` | `[8, 14]` | Set A | `m=4, L=25, e=0, c=0, ng=1` | MITM | no | [`qecc_100_58_9.json`](codes/qecc_100_58_9.json) |
| `[[103, 67, 8]]_2` | `[7, 11]` | Set A | `m=3, L=34, e=1, c=0, ng=1` | MITM | yes | [`qecc_103_67_8.json`](codes/qecc_103_67_8.json) |
| `[[104, 56, 10]]_2` | `[9, 16]` | Set A | `m=4, L=26, e=0, c=0, ng=1` | MITM | no | [`qecc_104_56_10.json`](codes/qecc_104_56_10.json) |
| `[[104, 60, 9]]_2` | `[8, 14]` | Set A | `m=3, L=34, e=2, c=0, ng=1` | MITM | no | [`qecc_104_60_9.json`](codes/qecc_104_60_9.json) |
| `[[105, 59, 10]]_2` | `[9, 15]` | Set A | `m=3, L=35, e=0, c=1, ng=1` | MITM | no | [`qecc_105_59_10.json`](codes/qecc_105_59_10.json) |
| `[[106, 64, 9]]_2` | `[8, 13]` | Set A | `m=5, L=21, e=1, c=0, ng=1` | MITM | no | [`qecc_106_64_9.json`](codes/qecc_106_64_9.json) |
| `[[108, 76, 7]]_2` | `[6, 10]` | Set A | `m=6, L=18, e=0, c=0, ng=1` | MITM | yes | [`qecc_108_76_7.json`](codes/qecc_108_76_7.json) |
| `[[110, 66, 9]]_2` | `[8, 14]` | Set A | `m=5, L=22, e=0, c=0, ng=1` | MITM | no | [`qecc_110_66_9.json`](codes/qecc_110_66_9.json) |
| `[[112, 80, 7]]_2` | `[6, 10]` | Set A | `m=7, L=16, e=0, c=0, ng=1` | MITM | yes | [`qecc_112_80_7.json`](codes/qecc_112_80_7.json) |
| `[[117, 67, 10]]_2` | `[9, 16]` | Set A | `m=3, L=39, e=0, c=0, ng=1` | MITM | no | [`qecc_117_67_10.json`](codes/qecc_117_67_10.json) |
| `[[117, 69, 10]]_2` | `[9, 15]` | Set A | `m=3, L=39, e=0, c=1, ng=1` | MITM | no | [`qecc_117_69_10.json`](codes/qecc_117_69_10.json) |
| `[[117, 75, 9]]_2` | `[8, 13]` | Set A | `m=3, L=39, e=0, c=1, ng=1` | MITM | no | [`qecc_117_75_9.json`](codes/qecc_117_75_9.json) |
| `[[118, 76, 9]]_2` | `[8, 13]` | Set A | `m=3, L=39, e=1, c=0, ng=1` | MITM | no | [`qecc_118_76_9.json`](codes/qecc_118_76_9.json) |
| `[[119, 93, 6]]_2` | `[5, 8]` | Set A | `m=7, L=17, e=0, c=1, ng=1` | MITM | yes | [`qecc_119_93_6.json`](codes/qecc_119_93_6.json) |
| `[[120, 76, 9]]_2` | `[8, 14]` | Set A | `m=5, L=24, e=0, c=0, ng=1` | MITM | no | [`qecc_120_76_9.json`](codes/qecc_120_76_9.json) |
| `[[120, 82, 8]]_2` | `[7, 12]` | Set A | `m=6, L=20, e=0, c=0, ng=1` | MITM | yes | [`qecc_120_82_8.json`](codes/qecc_120_82_8.json) |
| `[[121, 71, 10]]_2` | `[9, 16]` | Set A | `m=4, L=30, e=1, c=0, ng=1` | MITM | no | [`qecc_121_71_10.json`](codes/qecc_121_71_10.json) |
| `[[121, 75, 9]]_2` | `[8, 14]` | Set A | `m=5, L=24, e=1, c=0, ng=1` | MITM | no | [`qecc_121_75_9.json`](codes/qecc_121_75_9.json) |
| `[[121, 77, 9]]_2` | `[8, 14]` | Set A | `m=4, L=30, e=1, c=0, ng=1` | MITM | no | [`qecc_121_77_9.json`](codes/qecc_121_77_9.json) |
| `[[122, 78, 9]]_2` | `[8, 14]` | Set A | `m=5, L=24, e=2, c=0, ng=1` | MITM | no | [`qecc_122_78_9.json`](codes/qecc_122_78_9.json) |
| `[[124, 92, 7]]_2` | `[6, 10]` | Set A | `m=4, L=31, e=0, c=0, ng=1` | MITM | yes | [`qecc_124_92_7.json`](codes/qecc_124_92_7.json) |
| `[[125, 75, 10]]_2` | `[9, 16]` | Set A | `m=5, L=25, e=0, c=0, ng=1` | MITM | no | [`qecc_125_75_10.json`](codes/qecc_125_75_10.json) |
| `[[125, 81, 9]]_2` | `[8, 14]` | Set A | `m=5, L=25, e=0, c=1, ng=1` | MITM | no | [`qecc_125_81_9.json`](codes/qecc_125_81_9.json) |
