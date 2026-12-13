# Proof: Exact Rational Lower Bound on the 3D Uniform Electron Gas / Jellium Energy (PC-4731)

## Theorem

Let $w = c_{\mathrm{UEG}}(1,3)$ be the thermodynamic-limit indirect Coulomb energy per particle of the three-dimensional unit-density uniform electron gas (equivalently, the classical jellium energy per particle; Lewin–Lieb–Seiringer, arXiv:1905.09138, Theorem 1). Then
$$-1.4481060852971098022511106 < w \le w_{\mathrm{BCC}} \approx -1.44423075152697.$$
Moreover, let $L_*$ denote the supremum of the objective $-\frac{3}{2} - O(0)$ over all feasible $(E, O)$ with $O \in \operatorname{span}\{L_{2j+1}^{(1/2)}(2t) : 0 \le j \le 61\}$. Then $L_* < -1.44810608529710957$.

---

## 1. Positive-Definite Coulomb Minorant

With the Fourier convention $\widehat{h}(k) = \int_{\mathbb{R}^3} h(x) e^{-2\pi i k\cdot x}\,dx$, $t = \pi |x|^2$, $t_k = \pi |k|^2$, the 3D Coulomb kernel $g(x) = |x|^{-1}$ satisfies $\widehat{g}(k) = (\pi |k|^2)^{-1} = t_k^{-1}$.

Let $E(t) = \sum_{j=0}^{61} e_j L_{2j}^{(1/2)}(2t)$ and $O(t) = \sum_{j=0}^{61} o_j L_{2j+1}^{(1/2)}(2t)$, and define
$$f(x) = \frac{\operatorname{erf}(\sqrt{\pi}\,|x|)}{|x|} + e^{-t}\bigl(E(t) + O(t)\bigr).$$
Its continuous value at the origin is $f(0) = 2 + E(0) + O(0)$. Since $\operatorname{erf}(\sqrt{\pi}|x|)/|x|$ is the convolution of $g$ with the unit-mass Gaussian $e^{-\pi|x|^2}$, its Fourier transform is $e^{-t_k}/t_k$. Together with $\mathcal{F}[e^{-t} L_j^{(1/2)}(2t)](k) = (-1)^j e^{-t_k} L_j^{(1/2)}(2t_k)$, we obtain for $k \neq 0$:
$$\widehat{f}(k) = e^{-t_k}\!\left(\frac{1}{t_k} + E(t_k) - O(t_k)\right).$$

Define the residual $R(x) = g(x) - f(x)$. Using $\frac{\operatorname{erfc}(\sqrt{\pi}|x|)}{|x|} = \sqrt{\frac{\pi}{t}}\operatorname{erfc}(\sqrt{t}) = e^{-t} F_{1/2}(t)$ (with $F_{1/2}(t) = \sqrt{\pi/t}\,e^t \operatorname{erfc}(\sqrt{t})$),
$$R(x) = e^{-t}\bigl(F_{1/2}(t) - E(t) - O(t)\bigr).$$
Therefore, the two inequalities
$$F_{1/2}(t) - E(t) - O(t) \ge 0 \quad \text{and} \quad \frac{1}{t} + E(t) - O(t) \ge 0 \qquad \forall t > 0$$
ensure $R(x) \ge 0$ ($f(x) \le g(x)$ for $x \neq 0$) and $\widehat{f}(k) \ge 0$ for all $k \neq 0$.

Because $\widehat{f}(k) = O(|k|^{-2})$ near $k = 0$ (locally integrable in $\mathbb{R}^3$) and decays exponentially as $|k| \to \infty$, we have $\widehat{f} \in L^1(\mathbb{R}^3)$; thus $f$ is continuous, bounded, and positive definite. Similarly, $R(x) = O(|x|^{-1})$ near $x = 0$ and decays faster than any polynomial at infinity, so $R \in L^1(\mathbb{R}^3)$ with
$$\int_{\mathbb{R}^3} R(x)\,dx = \widehat{R}(0) = \lim_{k \to 0}\left(\frac{1 - e^{-t_k}}{t_k} - e^{-t_k}\bigl(E(t_k) - O(t_k)\bigr)\right) = 1 - E(0) + O(0).$$
Consequently,
$$f(0) + \int_{\mathbb{R}^3} R(x)\,dx = 3 + 2 O(0).$$

---

## 2. Finite-Volume UEG Inequality and Direct Thermodynamic Jellium Proof

### 2.1 Uniform Electron Gas (Finite Volume, Uniform in $N$)

Let $Q_N \subset \mathbb{R}^3$ have volume $N$, $\rho = \mathbf{1}_{Q_N}$, and let $\nu = \sum_{i=1}^N \delta_{x_i}$ be any random $N$-point configuration whose one-body intensity measure is $\rho(x)\,dx$. Since $f$ is bounded, continuous, and positive definite,
$$0 \le \mathbb{E}\iint f(x - y)\,d(\nu - \rho)(x)\,d(\nu - \rho)(y) = N f(0) + 2\mathbb{E}\sum_{i<j} f(x_i - x_j) - \iint f(x - y)\rho(x)\rho(y)\,dx\,dy,$$
where the cross term cancels against the background term using $\mathbb{E}[\nu] = \rho\,dx$. Since $R = g - f \ge 0$, discarding $\mathbb{E}\sum_{i<j} R(x_i - x_j) \ge 0$ and using $0 \le \rho \le 1$ gives
$$\mathbb{E}\sum_{i<j} g(x_i - x_j) - \frac{1}{2}\iint g(x - y)\rho(x)\rho(y)\,dx\,dy \ge -\frac{N}{2} f(0) - \frac{1}{2}\iint R(x - y)\rho(x)\rho(y)\,dx\,dy \ge -\frac{N}{2}\!\left(f(0) + \int_{\mathbb{R}^3} R\right).$$
Dividing by $N$ yields, uniformly for every $N \ge 1$ and without any periodization assumption,
$$\frac{\mathcal{E}_{\mathrm{UEG}}(Q_N)}{N} \ge -\frac{3}{2} - O(0) \implies w \ge -\frac{3}{2} - O(0).$$

### 2.2 Deterministic Classical Jellium (Thermodynamic Limit)

For any deterministic $N$-point configuration $\{x_1,\dots,x_N\} \subset \mathbb{R}^3$ (not restricted to lie inside $Q_N$) interacting with a uniform neutralizing background $\rho = \mathbf{1}_{Q_N}$, writing $g = f + R$ and using $R \ge 0$, $\iint f\,d(\nu - \rho)\,d(\nu - \rho) \ge 0$, and $\int_{Q_N} R(x_i - y)\,dy \le \int_{\mathbb{R}^3} R$ for every $x_i \in \mathbb{R}^3$ gives
$$\frac{\mathcal{E}_{\mathrm{Jel}}(x_1,\dots,x_N; Q_N)}{N} \ge -\frac{1}{2} f(0) - \int_{\mathbb{R}^3} R + \frac{1}{2N}\iint_{Q_N \times Q_N} R(x - y)\,dx\,dy.$$
Rewriting the last term as $\frac{1}{2}\int_{\mathbb{R}^3} R(z)\frac{|Q_N \cap (Q_N - z)|}{N}\,dz$, dominated convergence ($R \in L^1(\mathbb{R}^3)$) gives convergence to $\frac{1}{2}\int_{\mathbb{R}^3} R$ along any van Hove sequence of cubes $Q_N$. Hence
$$\liminf_{N \to \infty} \frac{\mathcal{E}_{\mathrm{Jel}}(Q_N)}{N} \ge -\frac{1}{2}\!\left(f(0) + \int_{\mathbb{R}^3} R\right) = -\frac{3}{2} - O(0).$$

---

## 3. Exact Stieltjes Minorant, Rational Verification, and Finite-Degree Ceiling

### 3.1 Stieltjes–Padé Rational Lower Approximation

For $\alpha > 0$, define the Stieltjes transform of the normalized gamma measure $d\mu_\alpha(u) = \Gamma(\alpha)^{-1} u^{\alpha - 1} e^{-u}\,du$ on $(0, \infty)$:
$$F_\alpha(t) = \int_0^\infty \frac{d\mu_\alpha(u)}{t + u} = \frac{1}{\Gamma(\alpha)}\int_0^\infty \frac{u^{\alpha-1} e^{-u}}{t + u}\,du.$$
For any integer $n \ge 1$, define
$$D_\alpha(t) = \sum_{k=0}^n \binom{n}{k}(\alpha + k)_{n-k} t^k, \qquad N_\alpha(t) = \sum_{k=1}^n \bigl([t^k] D_\alpha\bigr) \sum_{j=0}^{k-1} (-1)^j (\alpha)_j t^{k-1-j}.$$
Because $D_\alpha(-u)$ is a nonzero scalar multiple of the generalized Laguerre polynomial $L_n^{(\alpha-1)}(u)$, it is orthogonal to every polynomial of degree $< n$ with respect to $d\mu_\alpha$. Since $\bigl(D_\alpha(t) - D_\alpha(-u)\bigr)/(t + u)$ has degree at most $n - 1$ in $u$, polynomial division and orthogonality yield the exact remainder identity
$$F_\alpha(t) - \frac{N_\alpha(t)}{D_\alpha(t)} = \frac{1}{D_\alpha(t)^2}\int_0^\infty \frac{D_\alpha(-u)^2}{t + u}\,d\mu_\alpha(u) > 0 \qquad \forall t > 0,$$
with all coefficients of $D_\alpha$ strictly positive ($D_\alpha(t) > 0$ on $[0,\infty)$). Moreover, integrating by parts gives the exact recurrence
$$F_\alpha(t) = \frac{1 - \alpha F_{\alpha + 1}(t)}{t}.$$

### 3.2 Exact Rational Lower-Bound Verification

Setting $\alpha = 1/2$, $n = 30$, and using the 31 positive rational double roots $r_1 < \dots < r_{31}$ in `nodes.json` ($H_3(t) = \prod_{i=1}^{31}(t - r_i)^2$), `verify_certificate.py` solves the decoupled $62 \times 62$ rational interpolation systems
$$E \equiv \frac{1}{2}\!\left(\frac{N_{1/2}}{D_{1/2}} - \frac{1}{t}\right), \qquad O \equiv \frac{1}{2}\!\left(\frac{N_{1/2}}{D_{1/2}} + \frac{1}{t}\right) \pmod{H_3}$$
in exact integer arithmetic (verified row-by-row via $AX = Db$), checks exact integer divisibility producing positive-scaled integer quotients $\widetilde{Q}_{\mathrm{dir}}$ (degree 91) and $\widetilde{Q}_{\mathrm{rec}}$ (degree 62), and verifies strict positivity of all 1,104 direct-space and 756 reciprocal-space Möbius coefficients across $[0,16], [16,32], \dots, [160,176], [176, \infty)$. The resulting exact rational lower bound satisfies
$$-\frac{3}{2} - O(0) > -1.4481060852971098022511106.$$

### 3.3 Exact Finite-Degree Ceiling Certificate

Summing the two feasibility inequalities gives $2 O(t) \le F_{1/2}(t) + 1/t$ for all $t > 0$. For $i = 1,\dots,31$, define the 62 strictly positive rational quadrature points
$$s_{i,\pm} = r_i \pm 10^{-\max(3,\, 10 - \lfloor (i-1)/2 \rfloor)},$$
and solve the $62 \times 62$ rational moment system
$$\sum_{\ell=1}^{62} w_\ell L_{2j+1}^{(1/2)}(2 s_\ell) = -L_{2j+1}^{(1/2)}(0) \qquad (j = 0,\dots,61).$$
`verify_certificate.py` verifies exact satisfaction of all 62 equations and strict positivity $w_\ell > 0$ for all 62 weights, so $-O(0) = \sum_{\ell=1}^{62} w_\ell O(s_\ell)$ for every $O$ in the space. Combining the recurrence $F_{1/2}(t) = (1 - \frac{1}{2} F_{3/2}(t))/t$ with the order-42 Stieltjes lower bound $N_{3/2,42}(t)/D_{3/2,42}(t) < F_{3/2}(t)$ gives the exact rational upper bound $U_{1/2}(t) = \bigl(1 - \frac{1}{2} N_{3/2,42}(t)/D_{3/2,42}(t)\bigr)/t > F_{1/2}(t)$, certifying
$$L_* \le -\frac{3}{2} + \frac{1}{2}\sum_{\ell=1}^{62} w_\ell \bigl(U_{1/2}(s_\ell) + s_\ell^{-1}\bigr) < -1.44810608529710957,$$
within $2.312 \times 10^{-16}$ of our certified lower bound.
