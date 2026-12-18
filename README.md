# Elementary Resolution of the Matthews-Wehner-Winter Uniform-POVM Conjecture

Companion manuscript, exact rational verification suite, 50-digit arbitrary-precision checks, adversarial pytest suite, and pure-`Init` Lean 4.36.0 formalization for:

> **Lluis Eriksson**, *Elementary Resolution of the Matthews-Wehner-Winter Uniform-POVM Conjecture: Parity Interlacing, Dyson-Index Hierarchy, Asymmetric Prior Transition, and Bipartite Werner Laws* (2026).

## Main Results

1. **Theorem 1 (Direct Collapse, Resolution of MWW 2009 Conjecture, & Global Uniqueness):** Collapses the Matthews-Wehner-Winter (*Commun. Math. Phys.* 291, 813-843, 2009 / arXiv:0810.2327v2, Theorem 9) double binomial sum to $F(a, b) = \binom{a+b}{a}(a/(a+b))^a(b/(a+b))^b$, giving a direct elementary proof of balanced-split optimality $\lambda(\mathcal{U}_d) = F(\lfloor d/2 
floor, \lceil d/2 
ceil)$, strict componentwise and dimension monotonicity, and strict global uniqueness modulo unitary conjugation and overall sign (one orbit for even $d$, two orbits exchanged by negation for odd $d$), while analyzing the retrospective connection to Lemmas 12.3-12.7 of Helton, Klep, McCullough, and Schweighofer (2019).
2. **Theorem 2 (Parity Interlacing, Non-Asymptotic Bounds, & Odd-to-Even Sawtooth):** Proves tight non-asymptotic two-sided bounds, strict parity separation across $\sqrt{2/(\pi(d+1/2))}$, parity-split asymptotics through $O(d^{-5})$, and the exact sawtooth inequality $\sqrt{2m+1}\,\lambda(\mathcal{U}_{2m+1}) > \sqrt{2m+2}\,\lambda(\mathcal{U}_{2m+2})$ for every $m \ge 1$.
3. **Theorem 3 (Unified Dyson-Index $eta > 0$ Extension & $\mathbb{R} > \mathbb{C} > \mathbb{H}$ Hierarchy):** Strict convexity of $\phi(u) = u\ln u - \ln\Gamma(u+1)$ proves balanced-split optimality for every $eta > 0$, strict decrease of the balanced minimum in $d$, the strict hierarchy $\lambda(\mathcal{U}_d^{\mathbb{R}}) > \lambda(\mathcal{U}_d^{\mathbb{C}}) > \lambda(\mathcal{U}_d^{\mathbb{H}})$ for all $d \ge 2$, and exact quaternionic-complex scaling $F^{(4)}(a,b) = F^{(2)}(2a,2b)$.
4. **Theorem 4 (Asymmetric-Prior Rank Transition & Specht-Ratio Exponent):** For unequal priors $(1-q, q)$ with $q \in (0, 1/2)$, proves asymptotic breakdown of balanced-split optimality with exact logarithmic-mean rank-fraction limit $	heta^*(q) = (1-q-L(1-q,q))/(1-2q) \in (1/2, 1)$ and Sanov excess rate $E^*(q) = \ln S((1-q)/q) > E(1/2; q) > 0$, where $S(h)$ is the Specht ratio.
5. **Theorem 5 (Exact Bipartite Werner Laws, Real Crossing, & Local-Tomography Kernel):** Evaluates $W_d^{(eta)}$ for $eta \in \{1, 2\}$, showing $W_d^{(2)} = rac{2}{d+1}(1-1/d)^{d-1} > \lambda(\mathcal{U}_d^{\mathbb{C}})^2 \ge \lambda(\mathcal{U}_d^{\mathbb{C}} \otimes \mathcal{U}_d^{\mathbb{C}})$ for all $d \ge 2$, a sharp $d = 2 	o 3$ crossing in the real Werner-to-product ratio $W_d^{(1)} / \lambda(\mathcal{U}_d^{\mathbb{R}})^2$ ($W_2^{(1)} > \lambda(\mathcal{U}_2^{\mathbb{R}})^2$ vs. $W_d^{(1)} < 1/d \le \lambda(\mathcal{U}_d^{\mathbb{R}})^2$ for all $d \ge 3$), and the exact real product-measurement kernel $\lambda(\mathcal{U}_d^{\mathbb{R}} \otimes \mathcal{U}_d^{\mathbb{R}}) = 0$ for all $d \ge 2$ via $X = rac{1}{4} A \otimes A$.

## Reproducing All Verification Layers

```bash
# Layer 1: Zero-float exact rational verification (AST_AUDIT=(0,0,0))
python verify/verify_zero_float.py

# Layer 2: 50-digit arbitrary-precision mpmath verification (15 tanh-sinh quadrature checks)
python verify/hp_check.py

# Layer 3: Adversarial pytest suite (10 tests)
pytest -v -W error tests/test_all.py

# Layer 4: Pure-Init Lean 4.36.0 formalization & axiom audit (16 theorems)
cd lean && lake build && lake env lean -DwarningAsError=true UniformPovm/Audit.lean

# Layer 5: Manuscript PDF build & single-pass 30-digit parity audit
cd ../paper && pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
cd .. && python verify/check_tex_parity.py
```

## License

MIT License (c) 2026 Lluis Eriksson.
