# Data provenance and independent verification

## Published input

Brendan D. McKay maintains [Ramsey graphs at the Australian National University](https://users.cecs.anu.edu.au/~bdm/data/ramsey.html). The file [r45_24.g6](https://users.cecs.anu.edu.au/~bdm/data/r45_24.g6) was obtained on 22 December 2026, UTC+8. The supplied copy is losslessly gzip-compressed. Its graph6 records and their order are unchanged. The collection is covered by McKay's [data attribution notice](https://users.cecs.anu.edu.au/~bdm/data/) and the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/). Credit for the enumeration is due to B. D. McKay, S. P. Radziszowski and V. Angeltveit. No endorsement is implied.

- [McKay and Radziszowski, 1995](https://doi.org/10.1002/jgt.3190190304) prove the Ramsey number and give the earlier enumeration.
- [Angeltveit and McKay, Theorem 2.1](https://arxiv.org/pdf/1703.08768#page=2) give the complete count of 352,366 graphs. We use this external classification. Our certificate does not re-establish its completeness.
- [Ramsey Graph Repository](https://www.ramseygraphs.org/dataset/mckay-r45_24) gives the matching uncompressed digest.

## Generated certificate

Each line of `factors.txt.gz` gives a permutation of 24 vertices, one per letter from A to X, grouped in order into triples. An independent check reads the 24 required edge bits directly in the corresponding graph6 row. To search again, provide a previously unused output name with `python verify_factors.py --generate regenerated.gz`.

| File after decompression | Bytes | SHA-256 |
|---|---:|---|
| r45_24.g6 | 16,913,568 | `83ca4028f206b2fa4315ef219b8c2c57c7835209673dd8183d8fb4353bd4fdd0` |
| factors.txt | 8,809,150 | `1cdd883e345589f325c48cae607c39c3d73341daa9069597df14dd3e405deacd` |

The second digest identifies the included certificate. Other valid certificates need not have the same digest.

## Small graphs

`small_cases.py` constructs all the small inputs internally. No external generator is needed. Counts are by fixed representative of the remainder and by sorted neighborhood triples. Automorphisms of the remainder do not identify different triples in the count. The tables in the article agree with `small_out.txt`.

All verification commands run offline with Python 3.10 or later. No external Python library is required.
