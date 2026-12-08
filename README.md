# An $\Omega(n^{7/5}(\log n)^{1/5})$ Randomized Query Lower Bound for Monotone Graph Properties

**Author:** Serhat Tuna Atalay  
**Date:** December 2026

## Result

We strengthen Xiaoming Sun's $\Omega(n^{7/5})$ randomized query lower bound ([arXiv:2612.06110](https://arxiv.org/abs/2612.06110), December 3, 2026) for the 50-year-old **randomized Aanderaa–Karp–Rosenberg (Yao–Karp) conjecture** to:

$$R_{1/3}(f) = \Omega\bigl(n^{7/5}(\log n)^{1/5}\bigr) \qquad\text{and}\qquad R_0(f) = \Omega\bigl(n^{7/5}(\log n)^{1/5}\bigr)$$

for every nontrivial monotone property $f$ of undirected simple graphs on $n$ vertices (and analogously for balanced bipartite graph properties).

| Year | Authors | Lower Bound | Model |
|---|---|---|---|
| 1987 | Yao (JCSS 1991) | $\Omega(n(\log n)^{1/12})$ | $R_0(f)$ |
| 1988 | King (STOC 1988 / Combinatorica 1991) | $\Omega(n^{5/4})$ | $R_0(f), R_{1/3}(f)$ |
| 1991 | Hajnal (Combinatorica 1991) | $\Omega(n^{4/3})$ | $R_0(f), R_{1/3}(f)$ |
| 2001/2007 | Chakrabarti & Khot (ICALP 2001 / RSA 2007) | $\Omega(n^{4/3}(\log n)^{1/3})$ | $R_0(f)$ |
| Dec 3, 2026 | Xiaoming Sun (`arXiv:2612.06110`) | $\Omega(n^{7/5})$ | $R_{1/3}(f), R_0(f)$ |
| **Dec 8, 2026** | **This work** | **$\Omega(n^{7/5}(\log n)^{1/5})$** | **$R_{1/3}(f), R_0(f)$** |

## Proof Idea

Sun's proof extracts non-packing witnesses $E, Z \subseteq [p'] \times [q]$ ($p', q = \Theta(n)$) with $a = |\mathrm{rows}(E)| = O(x)$, $b = \Delta_{\mathrm{row}}(E) = O(x^2)$, $\ell = |\mathrm{cols}(Z)| \le \lceil q/2 \rceil$, $d = \Delta_{\mathrm{col}}(Z) = O(x^2)$, and $|Z| \le 3t = O(nx)$ (already guaranteed by Sun's Lemma 6), under $x^2 = o(n)$.

Sun's Lemma 12 discards $|Z| \le 3t$ and uses a worst-case linear union bound for forbidden columns, stalling at $x = \Omega(n^{2/5})$. We replace Lemma 12 with a **degree-stratified self-bounding packing theorem**:

1. Stratify $\mathrm{cols}(Z)$ at threshold $D_0 = \frac{3T}{q} q^{1/8}$ into heavy ($|J_{\mathrm{heavy}}| < q^{7/8}$) and light columns.
2. Under a uniformly random row injection $\sigma : \mathrm{rows}(E) \to [p']$, every light column has $< 60$ row collisions with probability $\ge 1 - q^{-4}$, leaving $\ge q - 60b > \ell$ conflict-free columns.
3. For each heavy column, dominate $|S_j| \sim \mathrm{Hypergeometric}(p', d_j, a)$ by i.i.d. $\mathrm{Bernoulli}(k_0/a)$ via Hoeffding (1963) + Kaas–Buhrman (1980), lower-bound $\mathbb{E}[X_j(S_{\mathrm{iid}})] \ge q^{15/16}$ by Jensen's inequality, and prove sharp upper-tail concentration for the $(1,0)$-self-bounding coverage function $g(S) = \frac{1}{b}|\bigcup_{r \in S} N_E(r)|$ via Boucheron–Lugosi–Massart (2000/2013).
4. Place heavy columns greedily first ($X_j > \frac{1}{2}q^{15/16} > q^{7/8} > |J_{\mathrm{heavy}}|$), then light columns ($X_j \ge \ell$).

## Verification

Zero-dependency Python 3 verification script:

```bash
python3 anc/verify.py
```

## Files
- [`main.tex`](main.tex) — Complete self-contained LaTeX proof (arXiv-ready).
- [`anc/verify.py`](anc/verify.py) — Standalone Python 3 verification script (Kaas–Buhrman exact rational check, Bennett/Chernoff check, $(1,0)$-self-bounding tests, asymptotic exponent audit, and direct greedy packing past Sun's Lemma 12 threshold).
- [`LICENSE`](LICENSE) — MIT License.
