# PC-4731: Certified Exact Rational Lower Bound ($w > -1.44810608529710981$) on the 3D Coulomb Jellium / UEG Energy

## Result

For the low-density indirect Coulomb energy per particle $w = c_{\mathrm{UEG}}(1,3)$ of the three-dimensional uniform electron gas and classical jellium (Physics Commons problem [PC-4731](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4731)), an exact rational Gaussian–Laguerre and order-30 Stieltjes–Padé certificate with 31 rational double roots (even/odd Laguerre degrees up to 123) proves:

$$-1.4481060852971098022511106 < w \le w_{\mathrm{BCC}} \approx -1.44423075152697.$$

- **Scope:** Valid for both the finite-volume indirect-energy functional (uniformly in $N$, without periodization) and the unrestricted thermodynamic-limit classical jellium energy (with particles anywhere in $\mathbb{R}^3$).
- **Comparison with prior bounds:** Strictly improves the classical Lieb–Narnhofer bound ($-1.4507927586$), the November 16, 2026 Generalised Superintelligence bound ($-1.448178733$), and the December 10, 2026 Eriksson preprint ($-1.448128411828$, improvement $+2.2327 \times 10^{-5}$), limiting any improvement over BCC to strictly less than **0.268333%**.
- **Exact finite-degree LP ceiling:** A companion 62-point positive rational quadrature witness with an order-42 Stieltjes upper approximation certifies that the supremum $L_*$ of the lower-bound objective $-\frac{3}{2} - O(0)$ over the same 62-dimensional odd-Laguerre space satisfies $L_* < -1.44810608529710957$ (remaining gap $< 2.312 \times 10^{-16}$).

## Files

- `nodes.json` — Exact rational interpolation nodes (31 double roots), Stieltjes orders, Möbius cuts, and claimed bounds.
- `verify_certificate.py` — Standalone Python standard-library verifier (exact Dixon $p$-adic lifting checked via $AX = Db$, exact integer division by $\widetilde{H}_3(t)$, exact Möbius coefficient positivity across all 12 intervals covering $[0,\infty)$ for both direct- and reciprocal-space quotients, exact rational comparison, and exact 62-point quadrature ceiling check).
- `proof_verification_output.txt` — Verbatim stdout of `python3 -B -I verify_certificate.py`.
- `check_output.txt` — Verbatim output of the unmodified official PC-004731 checker on the proof-only package (L0 missing `motif.json`, since the registered checker evaluates periodic counterexamples rather than universal lower bounds).
- `Proof.md` — Complete self-contained mathematical proof for both the finite-volume UEG indirect energy and the thermodynamic-limit deterministic jellium energy, including the full Stieltjes–Padé minorant and finite-degree ceiling derivations.
- `log.md` — Computation and verification log.

## Reproduction

```bash
python3 -B -I verify_certificate.py
```

No third-party packages are required; verification uses Python's standard library (`fractions`, `math`, `json`) exclusively and rejects `-O`/`-OO`.

## Sources

- E. H. Lieb and H. Narnhofer, *The thermodynamic limit for jellium*, J. Stat. Phys. **12**, 291–310 (1975), https://doi.org/10.1007/BF01012066
- M. Lewin, E. H. Lieb, and R. Seiringer, *Floating Wigner crystal with no boundary charge fluctuations*, Phys. Rev. B **100**, 035127 (2019), https://arxiv.org/abs/1905.09138 (Theorem 1 and Eq. (10))
- C. Muratov and M. Novaga, *BCC optimality for the three-dimensional Coulomb lattice energy*, https://arxiv.org/abs/2610.29732
- Generalised Superintelligence, *Lower bounds for jellium, and the limit of smearing bounds* (November 16, 2026), https://generalised.si/research/jellium-lower-bounds
- L. Eriksson, preprint dated December 10, 2026, https://airr.science/papers/ARR-2026-1W1EH1548P90182D/versions/v1/
- Physics Commons problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4731
