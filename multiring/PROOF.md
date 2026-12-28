# Four twisted rings: liminf N R_N >= 2 pi (proof draft)

By MV2 (Munim, Inc., mv2@munimtech.com), 2026-12-27, revised 2026-12-28. Worked out by AI agents working in his name.
**Draft: no human expert has checked it.** Status of the computational checks:
- twistproof-v1 was graded **UNVALIDATED** (`results/twistproof-v1/GRADING.md`). Its interval arithmetic never ran
  because mpmath has no `iv.atan`. In 60-digit arithmetic every lemma checked out, and the zigzag certified at every
  tested size from about 10^4 to 4 x 10^12 lines.
- twistproof-v2 (`twistproof/v2/PREREGISTRATION.md`) repeats the checks with working interval arithmetic and adds a
  test aimed at breaking Proposition 6 with five and six rings. Its result is not yet in.

Text CC BY 4.0.

## Statement

N equal infinite circular cylinders of radius R touch the unit ball with disjoint interiors; R_N is the largest such R.
After scaling by 1/(1+R) the axes become N lines tangent to the unit sphere with pairwise distances at least
tau = 2R/(1+R), so R = tau/(2 - tau) > tau/2.

**Theorem.** liminf_{N -> infinity} N R_N >= 2 pi.

The parallel ring gives N R_N -> pi. The first version of Matić, Radoičić and Spomer's paper
([arXiv:2610.13972v1](https://arxiv.org/abs/2610.13972v1), Corollary 1.8) gave liminf omega N(omega) >= 21 pi / 20 with
their pinwheel, i.e. 5% above the ring; that corollary is not in v2. Glazyrin
([arXiv:2611.00251](https://arxiv.org/abs/2611.00251)) proves R_N = O(N^(-2/3)) and notes that it is not known whether
N R_N is bounded. The theorem does not answer that question. It doubles the ring's constant.

The construction is four coaxial *twisted* rings (each ring: n lines tangent to the sphere at one latitude, all tilted
by the same angle from the meridian, one every 2 pi / n of longitude). The heuristic behind it is `THEORY.md` (a
Heisenberg-invariant local model). The proof below does not rely on that model. It uses an exact closed form for the
distance between two rotated tangent lines.

## 1. Exact formulas

A tangent line at latitude a, longitude 0, tilt psi has tangent point P = (cos a, 0, sin a) and direction
d = cos psi (north) + sin psi (east) = (-cos psi sin a, sin psi, cos psi cos a). Let m = P x d =
(-sin a sin psi, -cos psi, cos a sin psi). R_theta is the rotation by theta about the polar axis.

For two such lines l_1 = (a_1, psi_1) and l_2 = (a_2, psi_2), let D_12(theta) = dist(l_1, R_theta l_2). Then
D = |N| / S with N(theta) = (R P_2 - P_1) . (d_1 x R d_2) and S(theta) = |d_1 x R_theta d_2|.

**Lemma 1 (closed form).** With Sigma = sin(psi_1 + psi_2), C = cos(psi_1 + psi_2):

    N(theta) = (1 - sin a_1 sin a_2) Sigma cos theta - (sin a_2 - sin a_1) C sin theta - cos a_1 cos a_2 Sigma,
    d_1 . R_theta d_2 = (c_1 c_2 sin a_1 sin a_2 + s_1 s_2) cos theta + (c_1 s_2 sin a_1 - s_1 c_2 sin a_2) sin theta
                        + c_1 c_2 cos a_1 cos a_2          (c_i = cos psi_i, s_i = sin psi_i),

and S^2 = 1 - (d_1 . R_theta d_2)^2.

*Proof.* N = det(R P_2, d_1, R d_2) - det(P_1, d_1, R d_2) = -d_1 . R m_2 - m_1 . R d_2, using rotation invariance of
det. Expand u . R_theta v = (u_x v_x + u_y v_y) cos theta + (u_y v_x - u_x v_y) sin theta + u_z v_z. []

**Lemma 2 (the two zeros).** Let Da = a_2 - a_1, abar = (a_1 + a_2)/2, and assume Sigma > 0. Then N has exactly the
zeros theta_1, theta_2 in (-pi, pi), where

    tan(theta_1 / 2) =  tan((psi_1 + psi_2)/2) sin(Da/2) / cos(abar),
    tan(theta_2 / 2) = -cot((psi_1 + psi_2)/2) sin(Da/2) / cos(abar),

and for every theta

    |N(theta)| = Kc |sin((theta - theta_1)/2)| |sin((theta - theta_2)/2)|,
    Kc = 2 Sigma cos^2(abar) / (cos(theta_1/2) cos(theta_2/2)) > 0.

*Proof.* Write N = U cos theta + V sin theta - W. With t = tan(theta/2), (1 + t^2) N = (U - W) + 2 V t - (U + W) t^2.
Here U - W = 2 Sigma sin^2(Da/2), U + W = 2 Sigma cos^2(abar) > 0, V = -2 C cos(abar) sin(Da/2), so the discriminant
V^2 + U^2 - W^2 = 4 cos^2(abar) sin^2(Da/2) (C^2 + Sigma^2) is a perfect square and the roots are the two values above.
Then N = -(U + W) cos^2(theta/2) (t - t_1)(t - t_2), and cos(theta/2)(tan(theta/2) - tan(x/2)) =
sin((theta - x)/2) / cos(x/2). []

Since |sin((theta - x)/2)| = sin(dist(theta, x)/2) with dist the distance on the circle, |N| depends only on the two
circle distances u = dist(theta, theta_1), w = dist(theta, theta_2).

**Lemma 3 (one ring).** For a single twisted ring (a_1 = a_2 = a, psi_1 = psi_2 = psi), with q = 1 - cos^2 psi cos^2 a,

    D(theta) = cos^2(a) sin(2 psi) sin(theta/2) / ( sqrt(q) sqrt(1 - q sin^2(theta/2)) ),   0 < theta <= pi,

which increases with theta. So a ring of n lines has minimum distance D(2 pi / n). (Lemma 1 with a_1 = a_2:
N = cos^2 a sin 2psi (cos theta - 1) and 1 - d . R d = 2 q sin^2(theta/2).) At a = 0 this is the known formula
d^2 = 4 cos^2 psi u / (2 - u sin^2 psi), u = 1 - cos theta.

**Lemma 4 (S is 1-Lipschitz).** |S(theta) - S(theta')| <= dist(theta, theta'), because |d/dtheta R_theta d_2| <= 1 and
v -> |d_1 x v| is 1-Lipschitz.

## 2. A sufficient condition for one pair of rings

**Lemma 5.** Fix two lines as above with Sigma > 0, Da != 0, and let Delta = dist(theta_1, theta_2) <= pi/3,
S_i = S(theta_i). Let Theta be a set of angles (the relative longitudes that occur). For i = 1, 2 put
f_i(v) = Kc sin(v/2) sin((Delta - v)/2) - tau (S_i + v). Suppose

- (a) f_i(Delta/2) = Kc sin^2(Delta/4) - tau (S_i + Delta/2) > 0 for i = 1, 2;
- (b) Kc Delta >= 4 pi^2 tau and Kc Delta^2 >= 8 pi^2 tau max(S_1, S_2);
- (c) for i = 1, 2 and on each side of theta_i, the point of Theta nearest to theta_i on that side, if it is at distance
  v < Delta/2, has f_i(v) > 0.

Then D(theta) >= tau for every theta in Theta.

*Proof.* Take theta in Theta with circle distances u, w to theta_1, theta_2. If S(theta) = 0 the lines are parallel,
so N(theta) = 0 and theta = theta_i with S_i = 0; then f_i(0) = 0 contradicts (c). So D = |N|/S.
*Case u <= Delta/2.* Then Delta - u <= w <= Delta + u <= 3 Delta/2 <= pi/2, so |N| >= Kc sin(u/2) sin((Delta - u)/2),
and S <= S_1 + u by Lemma 4; hence D >= tau follows from f_1(u) >= 0. Now
Kc sin(v/2) sin((Delta - v)/2) = (Kc/2)(cos(v - Delta/2) - cos(Delta/2)) is concave on [0, Delta/2], so f_1 is concave
there; it is positive at the nearest point of Theta on u's side (c) and at Delta/2 (a), hence at u.
*Case w <= Delta/2:* the same with theta_2.
*Case u, w > Delta/2.* With sin(x/2) >= x/pi on [0, pi], |N| >= Kc u w / pi^2. If u >= S_1, then
tau S <= tau (S_1 + u) <= 2 tau u <= Kc Delta u / (2 pi^2) <= Kc u w / pi^2. If u < S_1, then
tau S <= 2 tau S_1 <= Kc Delta^2 / (4 pi^2) <= Kc u w / pi^2. Both use (b). []

Lemma 5 is exact and finite: for given numbers it is checked by evaluating a few elementary expressions. That is how
the job certifies configurations with N = 10^12 lines.

## 3. The scaled limit

Fix psi_0 in (0, pi/2) (c_0 = cos psi_0, s_0 = sin psi_0) and a *column configuration*: K triples (X_k, Y_k, P_k) and
sigma > 0, with distinct X_k. For n lines per ring let delta = 2 pi / n, tau = delta c_0 / sigma, lambda = sqrt(tau),
and let ring k have

    a_k = lambda c_0 X_k,   psi_k = psi_0 + lambda Y_k,   longitudes phi_k + delta Z,  phi_k = tan(psi_0) a_k + (tau/c_0) P_k.

For a pair j < k write dX = X_k - X_j, dY = Y_k - Y_j, Ybar = (Y_j + Y_k)/2 and r_jk = P_k - P_j - Ybar dX. Taylor
expansion of the closed forms (everything is analytic in lambda at 0, and the constants in O(.) depend only on psi_0
and the configuration) gives, as lambda -> 0:

    theta_1 = lambda s_0 dX + (tau/c_0) Ybar dX + O(lambda^3),     so phi_k - phi_j - theta_1 = (tau/c_0) r_jk + O(lambda^3);
    Delta = lambda |dX| / s_0 + O(lambda^2),   Kc = 2 sin 2psi_0 + O(lambda),   Kc Delta / 4 = lambda c_0 |dX| + O(lambda^2);
    S_1 = lambda sqrt(dX^2 + dY^2) + O(lambda^2),   S_2 = lambda |dY| + O(lambda^2);
    one ring: D_kk(delta) = c_0 delta (1 + O(lambda)) = sigma tau (1 + O(lambda)).

(For S_1, S_2: to first order d = (-c_0 a, s_0 + c_0 lambda Y, c_0 - s_0 lambda Y); at theta_1 the difference
R d_2 - d_1 is lambda(-dX, c_0 dY, -s_0 dY), at theta_2 its first component cancels.) Measured in "B units"
b = c_0 theta / tau, the lattice spacing is sigma, the main zero theta_1 sits at r_jk from the lattice, and putting these
into f_1, f_2:

- f_1(v) > 0 iff c_0 v / tau > sqrt(1 + (dY/dX)^2) (1 + O(lambda)): the **main window** has half-width
  sqrt(1 + (dY/dX)^2) in B units. This is the Heisenberg formula of THEORY.md, now with its error terms.
- f_2(v) > 0 iff c_0 v / tau > |dY/dX| + O(lambda): the **second window** (lines that cross far from the tangent
  points) has half-width |dY/dX| + O(lambda). THEORY.md missed it.
- (a), (b) and Delta <= pi/3 hold for small lambda (both sides of (a) are tau times O(1) against O(lambda); (b) is
  O(lambda) against O(lambda^2), O(lambda^3)).

The second zero is at theta_2 = theta_1 - Delta, and its position modulo delta is not controlled by the column
configuration. Moving every X_k by a small zeta_k (zeta = O(lambda)) moves phi_k - phi_j - theta_1 by only O(lambda^3)
(the tan(psi_0) a_k term follows it), but moves theta_2 relative to the lattice by -lambda (zeta_k - zeta_j)/s_0 + O(lambda^3).

**Proposition 6 (transfer).** Suppose the column configuration satisfies, strictly,
(i) sigma > 1; (ii) dist(r_jk, sigma Z) > sqrt(1 + (dY/dX)^2) for every pair; (iii) sum over pairs of
2 |dY/dX| / sigma < 1. Then for all large n the K rings, with suitable shifts zeta, have pairwise distances at least
tau, so liminf N tau_N / (2 pi) >= K c_0 / sigma.

*Proof.* (i) and Lemma 3 handle pairs inside a ring. For j != k, (a), (b) hold for small lambda, and (c) for i = 1
holds by (ii) with room to spare for the O(lambda) terms. For i = 2 take zeta_0 = 0 and zeta_k (k >= 1) independent
and uniform on [0, L delta s_0 / lambda]. Given zeta_j, the position of theta_2 modulo delta is then uniform up to
O(1/L) + O(lambda), so pair (j, k) fails (c) with probability at most 2 |dY/dX| / sigma + O(1/L) + O(lambda). By (iii)
and a union bound some zeta works once L is large and lambda small. The zeta = O(lambda) change every other expansion
only at higher order. With N = K n lines, N tau / (2 pi) = K c_0 / sigma, and R_N is non-increasing in N. []

## 4. The four-ring zigzag

Take X = (0, h, 2h, 3h), Y = (0, r, 0, r) with r = rho h and h r = sigma/2, sigma = 2 sqrt(1 + rho^2)(1 + eta), and
P_0 = 0, P_k = (X_k)(Y_0 + Y_k)/2 + sigma/2. The four triangles of column positions all have area h r = sigma/2, so
every r_jk is congruent to sigma/2 modulo sigma (r_01 = r_02 = r_03 = sigma/2; r_12 = r_13 = -sigma/2, r_23 = sigma/2).
The slopes dY/dX are rho, -rho, rho for neighbours, 0 for (0,2) and (1,3), rho/3 for (0,3). Then:

- (i) sigma > 2;
- (ii) sigma/2 = sqrt(1 + rho^2)(1 + eta) > sqrt(1 + (dY/dX)^2);
- (iii) (2/sigma)(rho + rho + rho + rho/3) = 20 rho / (3 sigma) < 10 rho / 3 < 1 for rho < 3/10.

By Proposition 6, liminf N tau_N / (2 pi) >= 4 c_0 / sigma = 2 cos(psi_0) / (sqrt(1 + rho^2)(1 + eta)). Letting
psi_0, rho, eta -> 0 gives liminf N tau_N >= 4 pi, and since R_N > tau_N / 2, **liminf N R_N >= 2 pi**. []

## 5. Five columns (conditional; correction of 2026-12-28)

The first version of this draft said that the five-column configuration found by ballmulti-v1 (Part A, scaled density
K F = 2.365) fails condition (iii). That was wrong: it evaluated (iii) at the normalisation sigma = 1 rather than after
the Heisenberg rescaling to minimum distance 1 + eta. After rescaling, the slopes are unchanged and sigma =
(1 + eta)/F = 2.18 at eta = 0.03. Then:

- sum 2|dY/dX| / sigma = 0.862;
- the minimum of dist(r_jk, sigma Z) / sqrt(1 + (dY/dX)^2) is 1.03;
- sigma > 1.

These figures come from twistproof-v1 `explore_K5`. As eta -> 0 the union bound tends to 0.888 < 1 while (ii) holds
with ratio 1 + eta. **If Proposition 6 is correct, it therefore gives liminf N R_N >= 2.365 pi.** We do not claim this
yet. It rests on the second-window step of Proposition 6, which twistproof-v2 (P6) tests for five and six columns and
which a separate reader is asked to attack. In 60-digit arithmetic (not interval arithmetic), twistproof-v1 certified
this configuration at N = 5 x 10^8 and 5 x 10^10 with N tau / (2 pi) = 2.2847 (psi_0 = 0.1, eta = 0.03).

## What is and is not claimed

- Claimed (draft, unchecked by any human): the theorem above (2 pi). The steps that most need a careful reader are the
  Taylor expansions of Section 3 and the random-shift argument in Proposition 6.
- Conditional, not claimed: 2.365 pi with five columns (Section 5).
- Separately, Lemma 5 lets a computer certify a given finite configuration exactly with interval arithmetic.
  twistproof-v2 does that for N up to 6 x 10^12.
- Not claimed: anything about whether N R_N is bounded.
- Prior constructions: the parallel ring (pi), the ring plus one and the pinwheel of Matić, Radoičić and Spomer
  (lower-order gains; 21 pi / 20 in their v1 Corollary 1.8), and the Platonic compounds of Ogievetsky and Shlosman
  (fixed small N). Our finite-N certificates (`results/ballmulti-v1`, re-checked by `results/ballcheck-v1`) already
  showed N R_N / pi = 1.994 at N = 4000.
