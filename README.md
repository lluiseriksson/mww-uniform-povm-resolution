# Exact Resolution of the Matthews-Wehner-Winter Uniform-POVM Conjecture

Companion manuscript, exact rational verification suite, 50-digit arbitrary-precision checks, adversarial pytest suite, and pure-`Init` Lean 4.36.0 formalization for:

> **Lluis Eriksson**, *Exact Resolution of the Matthews-Wehner-Winter Uniform-POVM Conjecture: Parity Interlacing, Dyson-Index Hierarchy, Asymmetric Phase Transition, and Real Data-Hiding Sub-Multiplicativity* (2026).

## Main Results

1. **Theorem 1 (Complete Resolution of MWW 2009 Conjecture & Global Uniqueness):** Collapses the Matthews-Wehner-Winter (*Commun. Math. Phys.* 291, 813-843, 2009, Theorem 9 / Eq. (17)) double binomial sum to $F(a, b) = \binom{a+b}{a}(a/(a+b))^a(b/(a+b))^b$, proving balanced-split optimality $\lambda(\mathcal{U}_d) = F(\lfloor d/2 \rfloor, \lceil d/2 \rceil)$, strict componentwise and dimension monotonicity, and strict global uniqueness of the optimal traceless operators in every dimension $d \ge 2$.
2. **Theorem 2 (Parity Interlacing, Sharp Bounds, & Odd-to-Even Sawtooth):** Proves non-asymptotic two-sided bounds, strict parity separation across $\sqrt{2/(\pi(d+1/2))}$, parity-split asymptotics through $O(d^{-5})$, and the exact sawtooth inequality $\sqrt{2m+1}\,\lambda(\mathcal{U}_{2m+1}) > \sqrt{2m+2}\,\lambda(\mathcal{U}_{2m+2})$ for every $m \ge 1$.
3. **Theorem 3 (Unified Dyson-Index $\beta > 0$ Extension & $\mathbb{R} > \mathbb{C} > \mathbb{H}$ Hierarchy):** Strict convexity of $\phi(u) = u\ln u - \ln\Gamma(u+1)$ proves balanced-split optimality for every $\beta > 0$, the strict hierarchy $\lambda(\mathcal{U}_d^{\mathbb{R}}) > \lambda(\mathcal{U}_d^{\mathbb{C}}) > \lambda(\mathcal{U}_d^{\mathbb{H}})$ for all $d \ge 2$, and exact quaternionic-complex scaling $F^{(4)}(a,b) = F^{(2)}(2a,2b)$.
4. **Theorem 4 (Asymmetric-Prior Phase Transition):** For unequal priors $(1-q, q)$ with $q \in (0, 1/2)$, proves breakdown of balanced-split optimality with exact logarithmic-mean limit $\theta^*(q) = (1-q-L(1-q,q))/(1-2q) \in (1/2, 1)$ and Sanov excess rate $E^*(q) > E(1/2; q) > 0$.
5. **Theorem 5 (Exact Bipartite Werner Laws & Real Strict Sub-Multiplicativity):** Sharpens the complex upper bound in MWW Corollary 17 by $(1-1/d)^{d-1} \to e^{-1}$ while proving $W_d^{(2)} > \lambda(\mathcal{U}_d^{\mathbb{C}})^2$ for all $d \ge 2$, and proves strict real sub-multiplicativity $\lambda(\mathcal{U}_d^{\mathbb{R}} \otimes \mathcal{U}_d^{\mathbb{R}}) \le W_d^{(1)} < 1/d \le \lambda(\mathcal{U}_d^{\mathbb{R}})^2$ for every $d \ge 3$ (with exact sign reversal at $d = 2$).

## Reproducing All Verification Layers

```bash
# Layer 1: Zero-float exact rational verification (AST_AUDIT=(0,0,0))
python verify/verify_zero_float.py

# Layer 2: 50-digit arbitrary-precision mpmath verification
python verify/hp_check.py

# Layer 3: Adversarial pytest suite
pytest -v -W error tests/test_all.py

# Layer 4: Pure-Init Lean 4.36.0 formalization & axiom audit
cd lean && lake build && lake env lean -DwarningAsError=true UniformPovm/Audit.lean

# Layer 5: Manuscript PDF build & digit-for-digit parity audit
cd ../paper && pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
cd .. && python verify/check_tex_parity.py
```

## License

MIT License (c) 2026 Lluis Eriksson.
