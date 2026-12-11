# Independent transversal blowups below the odd Haxell–Szabó threshold

**Author:** Linh V. H. Le (ORCID: [0009-0009-4743-5806](https://orcid.org/0009-0009-4743-5806))  
**Zenodo Archive (Concept DOI):** [https://doi.org/10.5281/zenodo.24963029](https://doi.org/10.5281/zenodo.24963029)  
**Source Problem:** [arXiv:2504.03950](https://arxiv.org/abs/2504.03950)  
**Read:** [Overview](OVERVIEW.pdf) · [Research Note](RESEARCH_NOTE.pdf)

We prove Conjecture 6.3 of Tang and Zhao (Forum of Mathematics, Sigma 14 (2026), e157): for every odd r ≥ 5 and every s ≥ 2 there is C = C(r, s) such that, for all large n, every r-partite graph with parts of size n and maximum degree at most (r − 1)n/(2r − 4) − C·n^(1 − 1/s) contains an independent set with exactly s vertices in every part. The heart of the argument is a supersaturation statement at the odd threshold: every such graph with maximum degree below (r − 1)n/(2r − 4) has a non-adjacent pair from distinct parts lying in Ω(n^(r − 2)) independent transversals. To prove it we show that in any independent-transversal-free r-partite graph slightly below the threshold, every critical edge lies in Ω(n^(r − 2)) independent transversals of the graph with that edge deleted. This combines the Haxell–Szabó induced matching configurations, a Markov bound on random blob replacements using antisymmetric weights, and three applications of the graph removal lemma. As a consequence, the minimum number of independent transversals at maximum degree k below the threshold is Θ(k²·n^(r − 2)) for 1 ≤ k ≤ n/(2r²); in particular f_r(n, 1) = Θ(n^(r − 2)) for every odd r ≥ 5, answering a question left open by Haxell and Szabó.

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
| [`OVERVIEW.pdf`](OVERVIEW.pdf) | Short standalone Overview of the result, obstruction, and proof mechanism |
| [`RESEARCH_NOTE.pdf`](RESEARCH_NOTE.pdf) / [`RESEARCH_NOTE.tex`](RESEARCH_NOTE.tex) | Complete self-contained Research Note (PDF and LaTeX source) |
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
