# Optimal-Leave Packings and Exact Decompositions of Random Hypergraphs and Regular Graphs

**Author:** James Kurz (`james.kurz@gmail.com`, [ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)), Independent Researcher

![Social Preview](assets/social-preview.png)

## Why This Matters

When you partition a large sparse network into exact copies of a fixed motif, the bulk of the edges pack. What remains is a thin, irregular leftover, and cleaning that leftover up has usually required the network to be nearly complete.

Delcourt, Kelly, and Postle (`arXiv:2402.17857`) packed cliques in sparse random graphs and decomposed random regular graphs into cliques. Cycles were still blocked by a degree floor on the order of $\sqrt{n}\log n$, and the method had not been lifted to hypergraphs. This paper handles cycles and $K_{2,t}$ with no such degree floor, packs sparse random hypergraph cliques down to explicit sufficient probabilities (with a leftover of order $n^{r-1}$), and, for loose hypergraph cycles only, decomposes random hypergraphs and random regular hypergraphs at densities where typical codegrees vanish. Conditioning on the rare event that the edge set is divisible preserves the exact decomposition.

## Main Results

- **Global random-hypergraph clique packings with optimal-order leave (Theorem 1):** In a $p$-thinning $G = J_p$ of any near-complete $r$-uniform host $J$, there is with high probability a reserve $X_0 \subseteq G$ such that every subset $T \subseteq X_0$ making $G - T$ divisible produces an exact $K_q^{(r)}$-decomposition of $G - T$, and every divisibility residue has a representative of optimal order $O_{q,r}(n^{r-1})$. Sufficient edge probabilities are $p \ge n^{-1/(2^r - 1) + \varepsilon}$ for simplices ($p \ge n^{-1/7 + \varepsilon}$ for $K_4^{(3)}$), $p \ge n^{-13/230 + \varepsilon}$ for $K_5^{(3)}$, and $p \ge n^{-1/D + \varepsilon}$ with $1/D = (r!/2 + o(1))q^{3-2r}$ as $q \to \infty$ with $r$ fixed, for general $K_q^{(r)}$. These are sufficient probabilities rather than sharp random thresholds.
- **Exact minimum leaves and random $d$-regular decompositions for cycles and $K_{2,t}$ (Theorem 2):** Avoiding the $\sqrt{n}\log n$ template degree floor via a low-congestion parity-polygon omni-absorber, every cycle $C_\ell$ ($\ell \ge 3$, $D = \ell/(\ell - 2)$) and every $K_{2,t}$ ($t \ge 2$, including odd $t$, $D = 2$) attains the exact minimum possible leave size in $J_p$ at $p \ge n^{-1/D + \varepsilon}$ (assuming $np(1 - p) \gg \log n$ when the degree greatest common divisor is $2$, and unconditionally for odd $t$). Moreover, uniform simple random $d$-regular graphs $G_{n,d}$ admit exact $F$-decompositions with high probability for all divisible $d \ge n^{1 - 1/D + \varepsilon}$.
- **Exact decompositions in the conditioned divisible model (Theorem 3):** Whenever $np(1 - p) \gg \log n$, conditioning $J_p$ on any attainable divisibility residue preserves the simultaneous reserve-decomposition property uniformly across all residues via a fixed-even-moment expansion. In particular, $G^{(r)}(n, p)$ conditioned on $K_q^{(r)}$-divisibility (including $K_4^{(3)}$ at $p \ge n^{-1/7 + \varepsilon}$ and $K_5^{(3)}$ at $p \ge n^{-13/230 + \varepsilon}$) decomposes exactly with high probability.
- **Loose cycles below the codegree scale and random regular $r$-graphs (Theorem 4):** Determines the exact absorber density threshold $d_{\mathrm{abs}}^{[r]}(C_b^{(r),\mathrm{loose}}) = \frac{b}{b(r - 1) - 2}$ ($r, b \ge 3$, strictly unattained), proves exact-minimum $e(G) \bmod b$ leaves in $G^{(r)}(n, p)$ down to $p \ge n^{-(r - 1) + 2/b + \varepsilon}$ (strictly below the codegree scale $n^{-1}$), and proves exact $C_b^{(r),\mathrm{loose}}$-decompositions of uniform simple random $d$-regular $r$-graphs $\mathbb{G}^{(r)}(n, d)$ across $n^{2/b + \varepsilon} \le d = o(n^{r - 1})$ whenever $r \mid nd$ and $b \mid (nd/r)$, using a lower binomial coupling paired with an array-switching high-moment upper bound.
- **Linear strip absorbers, sparse-reserve size law, and deterministic refinements (Theorems 5 & 6):** Linear-width strip transformers yield $K_q$-absorbers of optimal linear size $O_q(m(1 + 1/\varepsilon))$ and rooted degeneracy at most $4q$, pinning down the worst-case minimum absorber order inside a sparse reserve at $p = n^{-1/q}(\log n)^C$ ($Cq > 3$) to $\Theta_{q,k,C}(\log n / \log\log n)$ (with an analogous law for cycles at $C\cdot\frac{\ell}{\ell - 2} > 3$). Self-contained deterministic proofs also close the exact threshold $d_{\mathrm{abs}}(K_{2,t}) = 2$ for every $t \ge 2$ (strictly unattained) and tighten $K_5^{(3)}$ to $\frac{66}{5} \le d_{\mathrm{abs}}^{[3]}(K_5^{(3)}) \le \frac{230}{13}$ (with $\frac{66}{5}$ inadmissible).

For dedicated absorber-density thresholds ($d_{\mathrm{abs}}(K_{2,t}) = 2$, $K_q$, overlap cycles, and hypergraph cliques), see the companion repositories [`absorber-density-barriers`](https://github.com/jameskurz-personal/absorber-density-barriers) (`v2.0`) and [`clique-absorber-density`](https://github.com/jameskurz-personal/clique-absorber-density).

## Repository Layout

- [paper/paper.tex](paper/paper.tex) and [paper/paper.pdf](paper/paper.pdf): Complete self-contained manuscript (MSC 2020: `05C80`, `05C70`, `05C65`, `05B05`).
- [verify/verify_all.sh](verify/verify_all.sh): Single-command runner executing all three deterministic standard-library Python verification suites under `python3 -B -W error`:
  - `verify_exponents_and_tables.py`: Checks every row of the threshold table (including $K_5^{(3)}$ at $13/230$ and loose cycles below the codegree scale), fake-edge density dominance, asymptotic scaling $1/D_{\mathrm{sus}} \sim \frac{r!}{2} q^{3-2r}$, $645$ parameter triples of suspension and triple-blockwise inequalities, and sparse-reserve scaling exponents.
  - `verify_k2t_and_hypergraph_absorbers.py`: Runs exact $2^{18}$ subset zeta transforms on both $18$-vertex $K_5^{(3)}$ suspensions (the $\mathbb{F}_4$ polynomial suspension at $310/13$ and the $\mathbb{F}_2^2 \times \mathbb{F}_2^2$ affine-coset suspension at $230/13$ across all $48$ blocks), builds direct loose $3$-cycle absorbers certifying exact Dinkelbach rooted maxima ($6/7, 4/5, 24/31 \to 3/4$), checks all two-block $K_{2,3}$-trades on $n = 5..8$ vertices and the $K_{6,6}$ transpose trade, certifies exact rooted densities ($18/7, 30/13, 54/25$) of $C_{12}$ $K_{2,3}$-absorbers, and checks $12$ linear-width strip star transformers ($q = 4..7$, $h = 2, 4, 8$).
  - `verify_cells_and_divisibility.py`: Verifies alternating-end ear-clipping triangle loads ($\le 3$ up to $L = 512$), cell parity routing across all $1{,}024$ even subgraphs of $K_6$ (widths $1, 2, 3, 5$), fake-edge $i$-set divisibility residues, $50$ alternating $2^r$-transversal integer identities, exact Fourier residue uniformity for conditioned random graphs, and array-switching degree preservation and reverse-multiplicity bounds on an explicit $2$-regular $3$-graph on $9$ vertices.
- [CITATION.cff](CITATION.cff) and [LICENSE](LICENSE): Citation metadata and dual licensing (MIT for code; CC BY 4.0 for manuscript and documentation).
- [.github/workflows/verify.yml](.github/workflows/verify.yml): Continuous integration running Python verifiers and strict Tectonic LaTeX compilation.

## Reproducing Locally

```sh
bash verify/verify_all.sh
```

To rebuild the manuscript PDF with strict warning checks:

```sh
cd paper && tectonic -X compile paper.tex --keep-logs
```

## About, Scope, and Disclosure

The asymptotic probabilistic results (Theorems 1–5) are proved analytically in [paper/paper.tex](paper/paper.tex) building on the cited external inputs (Delcourt–Kelly–Postle, Delcourt–Postle, Henderson–Postle, Ehard–Glock–Joos, Behague–Il'kovič–Montgomery, Dudek–Frieze–Ruciński–Šileikis, and the van Emde Boas–Kruyswijk Davenport bound); the deterministic Python suite [verify/verify_all.sh](verify/verify_all.sh) independently verifies the finite absorber constructions, exact subset maxima, parity circuits, divisibility identities, switchings, and exponent arithmetic. All global edge probabilities reported here are sufficiency thresholds and do not establish sharp random thresholds.

James Kurz set the research program and sequence of goals, designed the adversarial multi-model verification workflow, and made all decisions on mathematical scope and standards. AI systems across independent model families (Anthropic, OpenAI, Google, and xAI) produced most of the written proofs, exposition, and deterministic Python verification scripts, with separate model families acting as adversarial referees and literature auditors. The author has not checked every line of every written proof by hand, and the manuscript has not yet undergone external human peer review; corrections are welcome at `james.kurz@gmail.com`.
