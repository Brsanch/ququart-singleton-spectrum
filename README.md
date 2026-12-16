# Binary-additive MDS codes on sixteen symbols and the ququart Singleton spectrum

Bryan Sanchez · Preprint · Revised manuscript · [Previous version 1.0.0](https://doi.org/10.5281/zenodo.25223057) · [Paper](paper.pdf) · [LaTeX source](paper.tex) · [Spectrum](spectrum.csv)

[Zenodo preprint](https://doi.org/10.5281/zenodo.25264295) · [GitHub v2.0.0](https://github.com/Brsanch/ququart-singleton-spectrum/releases/tag/v2.0.0) · [Download PDF](https://github.com/Brsanch/ququart-singleton-spectrum/releases/download/v2.0.0/paper.pdf) · [Verification archive](https://github.com/Brsanch/ququart-singleton-spectrum/releases/download/v2.0.0/ququart-singleton-spectrum-v2.0.0.zip) · [Checksums](SHA256SUMS)

**Two sharp thresholds.** A binary-additive MDS code on sixteen symbols with integral dimension and codimension at least four has length at most 17. At lengths 13–17 it is projective generalized Reed–Solomon up to a permutation and independent GL(4,2) changes at the sites. The threshold is sharp. A field-linear [12,4,9] code fails the reciprocal rank test even after allowing these local changes.

At lengths 12–17 every code in this range has a field-linear model. The [eleven-site lifting example](https://doi.org/10.5281/zenodo.25243540) shows sharpness. At length 12 the [catalog](boundary/classical.csv) gives 4, 4, 5, 4 and 4 classes in dimensions 4 through 8. Of these 21 classes, exactly six are outside GRS and admit no extension at fixed dimension. [Kéri’s scalar tables](https://old.sztaki.hu/~keri/n-arcs/index.htm) give the same counts. The additional assertion is exhaustion starting with arbitrary binary spaces. Both thresholds use integral symbol dimension and codimension at least four.

The earlier spectrum for unassisted binary-additive ququart stabilizers uses the compatibility graphs and alternating tests. Its proof is independent of the new classification at length twelve. Exactly 36 pairs (n,k) attain Singleton equality at distance at least three. For k = 0 we use minimum nonzero stabilizer weight. The self-dual lengths at this cutoff are 4, 6 and 10. The length-two Bell pair has distance two.

## Reproduce the finite calculations

From the root of an unmodified checkout run

```sh
python3 verify.py
```

Use Python 3.10 or later, the standard library and a C++17 compiler with POSIX threads and the GCC or Clang bit builtins. Set CXX to a compiler executable if needed. Use a writable, executable temporary directory. The programs use one worker each, in sequence. No downloads, external databases or prebuilt libraries are required. The verification environment was macOS on arm64, Python 3.12.3 and Apple Clang 21.0.0 (clang-2100.4.1.1). The manuscript uses pdfTeX 1.40.27 from TeX Live 2025. Run pdfLaTeX in a separate directory to keep the verification tree clean.

The default command verifies SHA-256 digests, compiles the generators and separate checkers in temporary directories, regenerates the classical and quantum records from the initial triples, compares them byte for byte, runs the checks below and recomputes the positive witnesses, both polynomial reductions and the CSV. A failure exits nonzero.

For a shorter check of the archived records use

```sh
python3 verify.py --check
```

This skips the original generators. Both modes regenerate the length-twelve classification and compare the two balanced adjacency algorithms. It still checks the covering maps for **every** one-site extension, reconstructs all normalized third rows, tests the pairs and recomputes triangles and alternating constraints. The intermediate branch counts in quantum/prefix.txt are compared in full during regeneration only. Both modes check final list sizes, including empty lists. Both commands reconstruct the C7 four-cliques and their larger minors. Allow several minutes for a single-worker run. The graph searches use different numbering and matrix encodings. The quantum search covers g = 6 and 7. The classical search covers g = 8 through 13. Both modes compare the partial-spread frame and map counts at four through nine sites and require each checker to reject an omitted extension. These tests compare counts and exercise the checkers. The coverage proofs appear in Appendix A. Within each family the generator and its cross-check were developed together. Hash checks establish consistency with the manifest. The mathematical reductions, the implementation, compiler and runtime remain part of the argument.

## What to expect

| Case | Checked result |
| --- | --- |
| C9 | 817 lists, 8,416 vertices, 60 edges |
| C8 | 1,777 lists, 12,682 vertices, 175 edges, 175 triangles, 70 edges in no triangle |
| C7 | 5,663 lists, 476 four-cliques, 56 singular restrictions, 420 projective GRS arrays |
| Sharpness | All 494 square minors pass, with reciprocal determinant 12 on rows 1–3 and columns 1, 2, 4 (one-based) |
| Seven sites | 1,311 assignments, 861 normalized extensions, all final forms of rank zero |
| Q6 | 80,931 stacks, 611,306 kernel vectors, 3,413 assignments, at most three survivors where 15 are necessary |
| Q7 | 48,648 vertices, 177,378,712 pairs, 1,190 edges, 580 triangles, each system of rank 42 |

Appendix B applies the same orbit bound to the twist in Section 3 and the family C(T,I) defined at the start of Section 4 of [Ma, Liu and Ding](https://doi.org/10.1016/j.ffa.2026.102829). In their extension setting (r ≥ 2), an MDS code of either form over 16 symbols with integral symbol dimension at least two has length at most three over the binary ground field or six over the quaternary ground field. Theorem A requires length at least eight.

Both verifier modes count the full-degree orbits for these two ground fields. They also check both trace coefficients in a length-15 example. A single local map changes the binary Schur-square dimension from 28 to 30. Puncturing that site gives dimension 28 in both cases. The length-12 obstruction uses a reciprocal minor after normalization.

C7 uses the graph shared with Q7. The classical check tests up to 1,715 minors per candidate and recovers a field of order 16 and reciprocal rank two for each survivor. The quantum check uses all triangles. These counts refer to labeled choices in the stored frames.

C8 uses triangles. Its edge count alone would not support the proof. The indicator product for length 14 reduces to zero. All 15 finite endpoints pass both field and binary tests. Shortening produces the 36 CSV entries, with 28,865 maximal binary block restrictions checked. The upper bounds also need the proofs in the paper, which include a local recomputation of the seven-site exclusion of Ball, Moreno and Simoens. No general nonadditive conclusion or classification of all stabilizer orbits is claimed.

## The twelve-site classification

The graph inputs come from [v1.0.0](https://doi.org/10.5281/zenodo.25223057). The programs under `boundary/` process every edge at g=8, every triangle at g=7 before testing forms, and every four-clique at g=6 in the newly generated balanced graph. They find 175, 552 and 1,250 valid presentations respectively. The balanced calculation tests 257,488,895 pairs by two procedures. Both use the same input and share code. Each surviving presentation has a common multiplication field. The program then compares projective semilinear orbits, lifts the two balanced exceptional groups and checks four explicit maps to Kéri's complete arc lists.

The [decision list](boundary/balanced/inventory.jsonl) records all 580 triangles at g=7 and all 1,752 four-cliques at g=6. The [530 rejection witnesses](boundary/balanced/witnesses.jsonl) give each frame, vertex tuple, selected rows and columns, packed blocks, binary rank and a nonzero right kernel vector. The row indices start with the two fixed rows and then follow the increasing vertex tuple. A block stores entry (i,j) at bit 4i+j. The vector has one four-bit entry per selected block column, least significant bit first.

Both verification modes reconstruct these cliques from the graphs by fixing the largest vertex. They check the same keys as the original traversal, test minors by column elimination and compare each decision and accepted array. For each rejection the verifier checks the vector by direct multiplication, recomputes rank by row elimination and rejects four deliberate changes to the witness. Four of the 28 rejected triangles require a minor of block order four. The other 24 triangles and all 502 rejected four-cliques first fail at order three. The two methods share the input frames, row data and graphs. No private repository or Git history is required.

For every dimension t, read the hexadecimal tail in the CSV by rows as a t × (12 − t) matrix. Prepend the t × t identity on the left. Each field element uses the polynomial X^4+X+1 with the constant bit first. The file already contains the transposed tails for dimensions 7 and 8, with the presentation counts left empty. The first ID of each orbit is zero based in its dimension. The projective order includes field automorphisms. Multiply by 15 for the binary group order. Site orbit sizes are given with multiplicity. The Galois column gives the order of the image on the field.

## Contents and conventions

Record integers are decimal. Indices start at zero within each size or frame. The normalized triple is horizontal, vertical and diagonal. Matrix bit positions start with the least significant bit. Identity is 33825.

* `classical/` contains spreads, lift and check, with headers and the data directory. Bit 4c+r is entry (r,c). Frames list size, ID and graph slopes including identity. Cover rows list child size, parent, added slope, child, three target indices and conjugator. Row records give g, ID, vertex and blocks including identity. Edges give g, ID and an increasing pair. The counts CSV includes all lists for g from 8 to 13. The post-enumeration script cores.py reconstructs cores.csv with the field elements and poles of the Cauchy configurations.
* `quantum/` contains spreads, rows, cases, check_lifts, check_cases, a matrix header and summary script. Bit 4r+c is entry (r,c). Representatives list size, ID and slopes after the triple. Maps list child size, parent, added slope, child and the four blocks of the ambient map by rows. Rows give g, ID and blocks after identity. Vertex numbers follow file order. Prefix counts correspond to graph lengths 2 through g.
* In the same directory, q6 gives ID, vertex, nullity and assignment count. Assignments give ID, vertex, packed forms, survivor count and surviving graph vectors. Low bits come first, six per form in order 01, 02, 03, 12, 13, 23 and four per vector site. File q7 gives ID and vertex, edge and triangle counts. Edges and triangles start with ID and increasing vertex numbers. Triangles append nullity. The by_rep CSV summarizes every list.
* `classical/rigidity.py` reads the row-major Q7 data. In `classical/c7.csv` each row gives the frame and four increasing vertex labels. A rejection lists the first singular restriction in the six-row stack and its binary rank. A success lists the reciprocal rank. The script also checks the length-12 witness and a singular control with all proper minors invertible.
* `scripts/seven.py` produces `seven.csv`, giving frame, four alternating matrices, number of escaping vectors and extension counts by final rank. `scripts/seven_check.cpp` validates the same result by binary elimination. `scripts/spectrum.py` compares the obstructions with explicit shortened witnesses.
* `scripts/ranks.py` reproduces `ranks.txt`, the triangle keys and 42 equation indices ordered as in Appendix A. `check.py` and `boolean_check.py` check endpoint and polynomial arithmetic. `spectrum.csv` lists n, k, d, g, t for distance at least three. `SHA256SUMS` covers all other distributed files.

## Attribution

The paper gives the prior parameter sources, including the six starred triples in McGuire's Table 2. The 12- and 13-site evaluation witnesses use his twist method. CertBounds records the corresponding parameters. The paper and numerical records are licensed under CC BY 4.0, and the verification software under MIT. No priority is inferred from table omissions.

The [CertBounds exclusion note](https://github.com/Brsanch/certbounds/blob/b199406d12561f427cc545935647b7ef9bf056a0/docs/design/ququart_spectrum.md) already gives the Q6 and Q7 exclusions and part of the classical rigidity argument. Version 1 also tests the four-cliques in the seven-column graph, establishes the sharp threshold of 13 and gives the complete 36-pair spectrum.

The matrices at lengths nine and ten are transcribed from Bryan Sanchez, [CertBounds revision ae00c0e5](https://github.com/Brsanch/certbounds/tree/ae00c0e5df668ac262ac23dffca15e0577d2511d), certificates 0f6c93df4ed5dd73f4ccaa51deca0384b0b6fdbae0c377c239c546f948a2e25b and 7ce5e88707ce61c8f2d0de13025f60355aee5fa4e3b377e775d7e61a3247388e. Only generator entries were extracted, with identity blocks abbreviated. Their [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) attribution is retained. The length-eleven generator comes from the [earlier ququart classification, version 1.0.3](https://doi.org/10.5281/zenodo.24615741) under MIT. See [LICENSE](LICENSE) for the scope of both licenses.
