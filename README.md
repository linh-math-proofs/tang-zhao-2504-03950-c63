# Independent transversal blowups below the odd Haxell–Szabó threshold

**Author:** Linh V. H. Le (ORCID: [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Zenodo Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.24963029](https://doi.org/10.5281/zenodo.24963029)  
**Source Problem:** [arXiv:2504.03950](https://arxiv.org/abs/2504.03950)  
**Read:** [Overview](SKETCH.pdf) · [Research Note](NOTE.pdf)

We prove Conjecture 6.3 of Tang and Zhao (*Forum of Mathematics, Sigma* 14 (2026), e157): for every odd $r \ge 5$ and every $s \ge 2$, every balanced $r$-partite graph $G \in \mathcal{G}_r(n)$ ($n \ge n_0$) with $\Delta(G) \le \frac{r-1}{2r-4}n - C n^{1-1/s}$ contains an $s$-blowup of an independent transversal. As a byproduct, we establish $f_r(n, t) = \Omega(t^2 n^{r-2})$ for all odd $r \ge 5$ and $1 \le t \le \Delta_r(n)$, and in particular $f_r(n, 1) = \Omega(n^{r-2})$.

## Verification status

| check | result |
|---|---|
| Companion computational sanity check | PASS — [`scripts/verify_alt.py`](scripts/verify_alt.py) (finite/numerical checks accompanying the paper proof, not a formal proof; requires `pip install numpy scipy`). |

## How to verify

**Prerequisites:**
- **Python 3.10+:** Install required packages: `pip install numpy scipy`.

```bash
git clone https://github.com/linh-math-proofs/tang-zhao-2504-03950-c63
cd tang-zhao-2504-03950-c63
python3 -m pip install numpy scipy
python3 scripts/verify_alt.py
```

## Repository layout

| path | what |
|---|---|
| [`SKETCH.pdf`](SKETCH.pdf) | Short standalone Overview of the result, obstruction, and proof mechanism |
| [`NOTE.pdf`](NOTE.pdf) / [`NOTE.tex`](NOTE.tex) | Complete self-contained Research Note (PDF and LaTeX source) |
| [`scripts/verify_alt.py`](scripts/verify_alt.py) | Independent standalone verification script(s) |
| [`CITATION.cff`](CITATION.cff), [`LICENSE`](LICENSE) | Citation metadata and Apache-2.0 license |

## Notes

- **AI assistance.** The proof search, computational verification, and exposition were developed with extensive assistance from AI language models. AI systems are not authors; the author takes full responsibility for the released work.

## License

This repository is licensed under the Apache License, Version 2.0 (SPDX: `Apache-2.0`); see [`LICENSE`](LICENSE).

## Citation

Citation metadata is also provided in [`CITATION.cff`](CITATION.cff):

```bibtex
@misc{le_2026_tang_zhao_2504_03950_c63,
  author       = {Linh V. H. Le},
  title        = {Independent transversal blowups below the odd Haxell–Szabó threshold},
  year         = {2026},
  doi          = {10.5281/zenodo.24963029},
  url          = {https://doi.org/10.5281/zenodo.24963029}
}
```
