# A Strict Upper Bound $C_{31b} < 0.677442958690899$ for the Four-Letter Chvatal-Sankoff Constant

## 1. Main Theorem

Let $\Sigma = \{0, 1, 2, 3\}$ be the four-letter alphabet, and let $X_n, Y_n \in \Sigma^n$ be independent uniformly random strings of length $n$. Let $L_n = \mathrm{LCS}(X_n, Y_n)$ denote the length of their longest common subsequence, and let
$$C_{31b} = \gamma_4 := \lim_{n \to \infty} \frac{\mathbb{E}[L_n]}{n}.$$
Logarithms are natural.

**Theorem 1.** Let $h = 7$, $b = 2h - 1 = 13$, $a = 3$, $k = b + a - 1 = 15$, and take the certified parameters of `[NW2026-31b]` on `[Son2026h]`'s prefix-padded bisimulation-reduced single-step mask-closed automaton $S^{**,\mathrm{red}}_{7,7}$ ($N = 626{,}120{,}518$ canonical $S_4$-orbits):
$$z = \frac{1617}{10000}, \qquad \lambda = \frac{2762742772}{10^{10}}, \qquad r = \frac{z^2}{\lambda(1 - 3z)}, \qquad q = \frac{z}{r},$$
$$\theta = q^3, \qquad H = \frac{1}{1 - r} - \frac{\theta}{1 - z}.$$
Then
$$C_{31b} \le \frac{2\log(4z) + 3 \cdot 4^{-15} \Delta}{\log \lambda} < \frac{677442958690899}{10^{15}} = 0.677442958690899,$$
where
$$\Delta = \log\frac{3H}{4} - \frac{1}{3}\log(4r) + \sum_{d=1}^{\infty} \frac{3 \theta^d}{d(4 - q^d)} \in [0.0028086444781666,\; 0.0028086444781667].$$

This strictly improves `[NW2026-31b]`'s exact direct transfer-matrix bound
$$\frac{2\log(4z)}{\log\lambda} \in [0.6774429586969989,\; 0.6774429586969990] < 0.677442958697$$
by at least $6.1003 \times 10^{-12}$ (and improves the displayed bound $0.677442958697$ by at least $6.101 \times 10^{-12}$).

## 2. Automaton Certificate and Canonical Paths

From `[Kir2026]` (Lemma 1, Lemma 2, Theorem 2, Theorem 3) and `[Son2026h]` (Lemmas A, B, C, D), the prefix-padded automaton $S^{**}_{7,7}$ (initialized at $q_0^* = (0^7, 0^7, 1^7, 1^7, \emptyset, \emptyset)$ after prepending $0^7$ to both $X$ and $Y$) is bisimulation-equivalent to $S^{**,\mathrm{red}}_{7,7}$. By `[NW2026-31b]`, $S^{**,\mathrm{red}}_{7,7}$ admits a strictly positive integer witness vector $V$ at $(z, \lambda) = (1617/10000, 2762742772/10^{10})$ satisfying
$$\left(z \overline{B} + \frac{z^2}{\lambda} \overline{C}\right) V \le V$$
at all $N = 626{,}120{,}518$ canonical $S_4$-orbits. Lifting $V$ to $v_q = V_{[q]} \ge v_{\min} > 0$ on the unquotiented state space gives $(z B + \frac{z^2}{\lambda} C) v \le v$.

For any accepted path $\pi$ starting at $q_0^*$ with $m(\pi)$ DIAG steps and projections $X_\pi, Y_\pi$, define its weight
$$w(\pi) = z^{|X_\pi| + |Y_\pi|} \lambda^{-m(\pi)}.$$
Because each DOWN and RIGHT transition carries weight $z$ and each DIAG transition carries weight $z^2/\lambda$, summing $(z B + \frac{z^2}{\lambda} C)^\ell v \le v$ over step lengths $\ell \le 2n$ yields a constant $C = v_{q_0^*} / v_{\min} < \infty$ such that
$$\sum_{\pi\text{ accepted},\; |\pi| \le 2n} w(\pi) \le (2n + 1) C. \tag{1}$$

For any $(X, Y) \in \Sigma^n \times \Sigma^n$ with $L_n = m \ge 1$, let $F(i, j) = \mathrm{LCS}(0^h X[1..i], 0^h Y[1..j])$. The canonical UP-first backtracking path from $(h + i_m, h + j_m)$ to $(h, h)$ (reversed) consists of $m$ segments $(\mathrm{RIGHT}(v'_r), \mathrm{DOWN}(u'_r), \mathrm{DIAG}(c_r))$, with $F$ constant along each inter-match segment, $F(I-1, J+1) < F(I, J+1)$ on every RIGHT step, $\mathrm{chars}(u'_r) \cap \mathrm{chars}(v'_r) = \emptyset$, and $c_r \notin \mathrm{chars}(u'_r) \cup \mathrm{chars}(v'_r)$.

## 3. Covering Lemma for Shortened Runs on $S^{**}_{h,h}$

Consider a maximal run of letter $c \in \Sigma$ in $X_\pi$ of length $\ell = p + s$, consisting of $p \ge 0$ DIAG($c$) steps and $s \ge 0$ DOWN($c$) steps. Because $c_r \notin \mathrm{chars}(u'_r)$ in every segment, no DOWN($c$) step can precede a DIAG($c$) step within the same $c$-run. Hence all $p$ DIAG($c$) steps come first, followed by all $s$ DOWN($c$) steps. Moreover, for $2 \le i \le p$, the $i$-th match segment of the run has empty DOWN phase ($u'_i = \varepsilon$) and takes the form $(\mathrm{RIGHT}(v'_i), \mathrm{DIAG}(c))$ with $v'_i \in (\Sigma \setminus \{c\})^*$. The $s$ DOWN($c$) steps appear consecutively within a single segment's DOWN phase.

**Lemma 2 (Covering Lemma for $S^{**}_{h,h}$, `[Tir2026-31b]`).** The following two shortenings can be applied simultaneously to the runs of any true canonical path $\pi$ of $(0^h X, 0^h Y)$, and the resulting path $\pi'$ is accepted by $S^{**}_{h,h}$ from $q_0^*$:
1. **Operation 1 (Skip shortening):** Reduce $s$ to any $s' \in \{0, 1, \dots, s\}$ by deleting $s - s'$ of the $s$ consecutive DOWN($c$) steps.
2. **Operation 2 (Match shortening, zero gap modification):** If $p \ge b = 2h - 1$, reduce $p$ to any $p' \in \{b, b+1, \dots, p-1\}$. Let $w = p - p' \ge 1$ and delete the match segments numbered $h+1, \dots, h+w$ of the run (leaving all retained gaps untouched).

*Proof.* We maintain at every true cell $(I, J)$ along the retained steps (with $e$ deleted match segments so far, and $L_{\mathrm{mach}} = h + (\text{DIAG steps taken in } \pi')$) the boundary invariant:
- $L_{\mathrm{mach}} + e = F(I, J)$,
- strictly increasing true row labels $\phi(0) < \dots < \phi(h) \le I$ (with $\phi(h) = I$ at the end of every DIAG step) and column labels $\psi(0) < \dots < \psi(h) = J$ matching $x_1 \dots x_h$ and $y_1 \dots y_h$,
- $W_{\mathrm{col}}[r] + e \le F(\phi(r), J)$ ($0 \le r \le h$) and $W_{\mathrm{row}}[s] + e \le F(I, \psi(s))$ ($0 \le s \le h$), where $W_{\mathrm{col}}[r] = L_{\mathrm{mach}} + D_{\mathrm{col}}[r]$ and $W_{\mathrm{row}}[s] = L_{\mathrm{mach}} + D_{\mathrm{row}}[s]$,
- at the start of each segment $V_{\mathrm{forb}} = U_{\mathrm{forb}} = \emptyset$, and within a segment with target DIAG letter $c^*$, every $d \in V_{\mathrm{forb}}$ is forbidden for remaining DOWN and DIAG steps, $U_{\mathrm{forb}} = \emptyset$ in the RIGHT phase, and every $d \in U_{\mathrm{forb}}$ satisfies $d \neq c^*$.

**Normal steps and Operation 1.** By monotonicity of $F$, skipping a DOWN($c$) step from $(I_{\mathrm{prev}}, J)$ to $(I, J)$ with $F(I_{\mathrm{prev}}, J) = F(I, J) = L_0$ preserves $W_{\mathrm{col}}[r] + e \le F(\phi(r), J)$ (with $\phi(h) = I_{\mathrm{prev}} < I$ and equality at $r = h$) and $W_{\mathrm{row}}[s] + e \le F(I, \psi(s))$. For any letter $d \in \Sigma$, induction on the single-row and single-column recurrences yields $\mathrm{row}_d[h] \le F(\tilde X[1..I]\,d, \tilde Y[1..J]) - L_0$ and $\mathrm{col}_d[r] \le F(\tilde X[1..\phi(r)], \tilde Y[1..J]\,d) - L_0$. Thus:
- Every letter added to $V_{\mathrm{forb}}$ via $R_{\mathrm{forb}}$ (resp. to $U_{\mathrm{forb}}$ via $C_{\mathrm{forb}}$) is forbidden by Lemma 1(4)-(5) of `[Kir2026]` for remaining DOWN/DIAG steps (resp. DIAG steps);
- Every retained RIGHT($d$) step satisfies $U_{\mathrm{forb}} = \emptyset$, $\mathrm{col}_d[h] = 0$, and $\mathrm{col}_d[h-1] \le F(I-1, J+1) - L_0 < 0$ (since $\phi(h-1) < \phi(h) = I$ in the RIGHT phase);
- Every retained DOWN($d$) step satisfies $d \notin V_{\mathrm{eff}}$ and $\mathrm{row}_d[h] = 0$, and shifts $\phi$ strictly increasingly;
- The segment's DIAG($c^*$) step satisfies $c^* \notin V_{\mathrm{eff}} \cup U_{\mathrm{forb}} \cup C_{\mathrm{forb}}$, $\mathrm{row}_{c^*}[h] = \mathrm{col}_{c^*}[h] = 0$, resets $V' = U' = \emptyset$, and restores $\phi(h) = I + 1$, $\psi(h) = J + 1$.
- Because $c^* \notin V'' \cup U'' \cup C_{\mathrm{forb}}(q')$ at every intermediate state (and $V'' = U'' = R_{\mathrm{forb}} = C_{\mathrm{forb}} = \emptyset$ immediately after DIAG), $\mathrm{close}(q')$ never rejects.

**Operation 2.** At the true corner $(i, j)$ after the $h$-th DIAG($c$) match of the run, we have $V_{\mathrm{forb}} = U_{\mathrm{forb}} = \emptyset$, $x_1 = \dots = x_h = c$, $\phi(a) = i - h + a$ ($1 \le a \le h$), and $\phi(0) \le i - h$. Let $(i + w, j')$ be the true corner after the $(h + w)$-th DIAG($c$) match. Relabel the column edge to $\phi'(a) = i + w - h + a$ ($0 \le a \le h$). Because $\tilde X[\phi(a)+1 .. \phi'(a)]$ contains $c^w$ and $\tilde Y[j+1 .. j']$ contains the $w$ deleted matched $c$'s,
$$W_{\mathrm{col}}[a] + e + w \le F(\phi(a), j) + w \le F(\phi'(a), j') \qquad (0 \le a \le h),$$
with equality at $a = h$, and $x_a = c = \tilde X[\phi'(a)]$ for $1 \le a \le h$.

During the $p' - h$ retained match segments $h + w + 1, \dots, p$ (each consisting solely of RIGHT steps and DIAG($c$), with zero DOWN steps), track the divider index $k_{\mathrm{div}}$ corresponding to the $h$-th match column ($j$ on the old side, $j'$ on the new side). After $t \in \{0, \dots, p' - h - 1\}$ of these segments:
- Old columns $s \le k_{\mathrm{div}}$ satisfy $W_{\mathrm{row}}[s] + e \le F(i + t, \psi(s))$;
- New columns $s \ge k_{\mathrm{div}}$ satisfy $W_{\mathrm{row}}[s] + e + w \le F(i + w + t, \psi_{\mathrm{new}}(s))$;
- At $s = k_{\mathrm{div}}$, appending $c^w$ on both sides gives $F(i + t, j) + w \le F(i + w + t, j')$.

Every RIGHT($d$) step tests only $U_{\mathrm{forb}} = \emptyset$, $\mathrm{col}_d[h] = 0$, and $\mathrm{col}_d[h-1] < 0$, which depend solely on the already-relabelled column edge $\phi'$ (offset $e + w$) and therefore succeed. For the letter $c$ itself, $\tilde X[1..i+t]\,c$ followed by $c^w$ equals $\tilde X[1..i+w+t]\,c$, so
$$F(\tilde X[1..i+t]\,c,\; \tilde Y[1..j]) + w \le F(\tilde X[1..i+w+t]\,c,\; \tilde Y[1..j']).$$
Thus across the divider, $L_{\mathrm{mach}} + \mathrm{row}_c[s] + e + w \le F(i + w + t + 1, \psi_{\mathrm{new}}(s))$ for all $k_{\mathrm{div}} \le s \le h$. Consequently, at every step of segments $h + w + 1, \dots, p$, we have $\mathrm{row}_c[h] \le 0$ (hence $c \notin R_{\mathrm{forb}}$), $c \notin C_{\mathrm{forb}}$, and $U_{\mathrm{forb}} = \emptyset$, so $c$ is never added to $V_{\mathrm{forb}}$ and $\mathrm{close}(q')$ never rejects. Each DIAG($c$) step is therefore accepted, updates $dy$ from $\mathrm{row}_c$ (preserving the divider invariant for $t + 1$), and resets $V' = U' = \emptyset$.

After all $p' - h \ge h - 1$ segments are processed:
- If at least $h$ new columns were added, then $k_{\mathrm{div}} \le 0$, so all $h$ letters $y_1 \dots y_h$ and column $0$ are already governed by the new labels with offset $e + w$.
- Otherwise $p' = 2h - 1$ and all $h - 1$ segments had empty RIGHT phases, so $k_{\mathrm{div}} = 1$, $y_1 = c = \tilde Y[j']$ already satisfies $W_{\mathrm{row}}[1] + e + w \le F(i + w + t, j')$, and relabelling $\psi_{\mathrm{new}}(0) = j' - 1$ places the $w$ matched $c$'s (the $h$-th through $(h+w-1)$-th matches) inside $(\psi(0), j' - 1]$, restoring $W_{\mathrm{row}}[0] + e + w \le F(i + t, \psi(0)) + w \le F(i + w + t, \psi_{\mathrm{new}}(0))$.

In both cases the general invariant is fully restored at the end of the run. $\square$

## 4. Preimage Weights, Quantile-Matching Redistribution, and KL Bound

Fix $h = 7$, $b = 13$, $a = 3$, $k = 15$, and define for $t \ge 0$:
$$P_t = \frac{3}{4}\left(\frac{1}{4}\right)^t = 3 \cdot 4^{-t-1}, \qquad Q_t = \frac{r^t(1 - \theta q^t)}{H}, \qquad g_t = \frac{P_t}{Q_t}.$$
Set $g(\ell) = 1$ for $\ell < 15$, $g(15 + t) = g_t$ for $t \ge 0$, and $G(A) = \prod_{\text{runs of } A} g(\text{run length})$.

1. **Preimage bound.** Fixing the output path $\pi'$, the run index, and $(p, s) \to (p', s')$ with $\ell' = p' + s' \ge 15$: restoring $s - s'$ DOWN($c$) steps has at most one position (after the $s'$ remaining DOWN($c$) steps if $s' \ge 1$, or at the start of the DOWN phase immediately following the $p'$-th DIAG($c$) if $s' = 0$), contributing factor $z^{s - s'}$; restoring $w = p - p'$ match segments $(\mathrm{RIGHT}(v'), \mathrm{DIAG}(c))$ ($v' \in (\Sigma \setminus \{c\})^*$) immediately after the $h$-th DIAG($c$) sums over all $3^{|v'|}$ choices of $v'$ to $\left(\sum_{m \ge 0} 3^m z^{m+2}/\lambda\right)^w = r^w$. Thus $\sum_{\text{preimages}} w(\pi) \le w(\pi') \mu(d, s)/\mu(d', s')$, where $\mu(d, s) = r^d z^s$ ($d = p - 13 \ge 0$).

2. **Redistribution ($p \ge 13$ and $p < 13$).** Exact rational evaluation at $(z, \lambda) = (1617/10000, 2762742772/10^{10})$ confirms $0 < z < r < 1/4$, $0 < q, \theta < 1$, and $g_0 \le 0.97059132 < 1 < 1.05058642 \le g_1$. Since $g_{t+1}/g_t = \frac{1}{4r} \frac{1 - \theta q^t}{1 - \theta q^{t+1}}$ is strictly increasing in $t$, we have $g_0 < 1 < g_1 < g_2 < \dots$, so $\sum_{i \le t} Q_i > \sum_{i \le t} P_i$ for all $t \ge 0$.
   - For $p \ge 13$ ($d + s = 2 + t$), $\sum_{d+s=2+t} \mu(d, s) = \frac{r^2 H}{1 - q} Q_t$. Quantile matching moves $P$ downward in length $t \to t' \le t$ onto $Q$, and matching quantiles of the truncated geometric distribution $q^s$ on $0 \le s \le M$ when $M \to M - 1$ moves $s' \in \{s - 1, s\}$ (since $(1 - q^s)(1 - q^{M+1}) \le (1 - q^{s+1})(1 - q^M)$), so both $s' \le s$ and $d' \le d$.
   - For $p < 13$, only $s$ decreases ($z^s g_t \to z^s$). Since $z^t / Q_t = H q^t / (1 - \theta q^t)$ is strictly decreasing in $t$ and $g_t - 1$ changes sign once from negative ($t = 0$) to positive ($t \ge 1$) with $\sum_{t \ge 0} Q_t(g_t - 1) = 0$, Chebyshev's inequality gives $Z(0) = \sum_{t \ge 0} z^t(g_t - 1) < (z/Q_1)\sum_{t \ge 0} Q_t(g_t - 1) = 0$ (also certified directly via exact rational tail bound $Z(0) \le -0.0130659604 < 0$), hence every initial partial sum $\sum_{t=0}^T z^t(g_t - 1) < 0$.
   Processing runs left to right (never shortening below $\ell' = 15$, so run indices and letters are preserved) yields
   $$\sum_{\pi \in \mathcal{C}_n,\; m(\pi) \ge 1} w(\pi) G(X_\pi) \le (2n + 1) C. \tag{2}$$

3. **Uniform inputs and KL limit.** Appending one letter to $A$ multiplies $G(A)$ by at most $1/(4r)$ (for $t = 0$, $g_0 < 1 < 1/(4r)$; for $t \ge 1$, $g_t/g_{t-1} = \frac{1}{4r}\frac{1 - \theta q^{t-1}}{1 - \theta q^t} < \frac{1}{4r}$). Since $4z < 4r < 1$, each canonical path $\pi$ consuming $(i, j)$ letters contributes at most $4^{-i-j}\lambda^{-m(\pi)} G(X_\pi)(4r)^{-(n-i)} \le (4z)^{-2n} w(\pi) G(X_\pi)$ to $\mathbb{E}[\lambda^{-L_n} G(X)]$. By (2) and Jensen's inequality,
   $$-(\log \lambda)\mathbb{E}[L_n] + \mathbb{E}[\log G(X)] \le -2n\log(4z) + \log(1 + (2n + 1)C).$$
   In a uniform 4-letter string, an interior maximal run of length $\ell$ starts at a given index with probability $\frac{3}{4} \cdot 4^{-(\ell - 1)} \cdot \frac{3}{4} = 9 \cdot 4^{-\ell-1}$, so
   $$\lim_{n \to \infty} \frac{\mathbb{E}[\log G(X)]}{n} = \sum_{\ell \ge 15} 9 \cdot 4^{-\ell-1} \log g(\ell) = 3 \cdot 4^{-15} \sum_{t \ge 0} P_t \log\frac{P_t}{Q_t} = 3 \cdot 4^{-15} \Delta.$$
   Using $\sum_{t \ge 0} P_t = 1$, $\sum_{t \ge 0} t P_t = 1/3$, and $\sum_{t \ge 0} P_t q^{dt} = 3/(4 - q^d)$ yields the closed form for $\Delta$ in Theorem 1. Dividing by $n$ and letting $n \to \infty$ completes the proof. $\square$

## 5. Exact Zero-Float Verification

The standalone pure-Python 3 stdlib script `verify_c31b_v2.py` (zero floats, zero `math`/`random` imports, zero `assert` statements, verified via self-AST audit, passes `python3 -W error verify_c31b_v2.py`) certifies every rational inequality, exact `atanh` logarithm enclosure, geometric series tail, `[Son2026h]` and `[NW2026-31b]` calibrations, a deterministic 120-trial Covering Lemma audit on $S^{**}_{3,3}$ and $S^{**}_{7,7}$ (including 140 forced $k_{\mathrm{div}} = 1$ zero-gap hits, 0 rejections), and 7/7 planted-error negative controls in ~1.2 seconds.
