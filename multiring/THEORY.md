# Several twisted rings can beat the parallel ring (hand derivation, not yet checked by computation)

By MV2 (Munim, Inc., mv2@munimtech.com), 2026-12-16. Worked out by AI agents in his name; **no human expert has
checked it, and no computation has tested it yet.** The study in this folder (`multiring.py`, pre-registered in
`PREREGISTRATION.md`) is that test. Text CC BY 4.0.

## The question

N equal cylinders of radius R touch the unit ball with disjoint interiors; R_N is the largest possible R. Scaling by
1/(1+R) turns this into N lines tangent to the unit sphere with pairwise distance at least tau = 2R/(1+R), so
R = tau/(2 - tau) and N R_N is about N tau_N / 2 for large N.

- The parallel ring gives N tau -> 2 pi, i.e. liminf N R_N >= pi. The ring plus one line (Matić, Radoičić, Spomer,
  arXiv:2610.13972) and their two-group "pinwheel" (their Section 4, after Ogievetsky and Shlosman) improve only
  lower-order terms: they fit n+1 or n+2 lines at the ring-of-n separation.
- Glazyrin (arXiv:2611.00251) proves R_N = O(N^(-2/3)) and writes: "It is not even known whether N R_N is
  bounded."

So the known constant is pi on the lower side, and the upper side allows N R_N to grow like N^(1/3).

## 1. The local model near the sphere

Take a point of the sphere, the tangent plane as the (x, y) plane and the outward normal as z. The sphere is
z = -(x^2 + y^2)/2 + O(|x|^4). A line tangent at (a, b) with direction (1, eps, -(a + b eps)) is tangent to that
surface. Now scale with lambda = sqrt(tau):

    a = lambda X,   eps = lambda Y,   b = tau B,   distances = tau D.

Dropping terms that are smaller by a factor lambda, the exact distance between two such lines i, j is (direct
computation with d_i = (1, eps_i, -a_i), P_i = (a_i, b_i, -a_i^2/2); the triple product is
da (da * eps_mean - db), and |d_i x d_j| = sqrt(da^2 + deps^2) to leading order):

    D_ij = | dB - Ybar dX | * |dX| / sqrt(dX^2 + dY^2),     Ybar = (Y_i + Y_j)/2.

Remarks.
- The closest points sit within O(lambda) of the tangent points, so the model is local.
- In the limit these are lines tangent to the parabolic cylinder z = -x^2/2, and the curvature across the lines
  drops out.
- With gamma = B - XY/2, the quantity dB - Ybar dX is the central coordinate of g_i^{-1} g_j in the Heisenberg
  group with coordinates (X, Y, gamma). So the distance is **left-invariant under a Heisenberg group**: translations
  in X, shears in Y, and shifts in B.
- If dX = 0 but dY != 0, then D = 0 at this order. Lines tangent at the same "along" position must be parallel.
- Parallel lines (dX = dY = 0) have D = |dB|.

## 2. Columns and the two-column bound

A **column** is a set of lines with the same (X, Y) and B in a 1-separated set. Globally it is a coaxial twisted
ring: lines tangent at one latitude, all tilted by the same angle from the meridian, one per longitude step.

- The parallel ring is one column with spacing 1, so its density is 1 line per unit of B.
- For two columns, the cross-pair condition reads |B_j - B_i - s_ij| >= L_ij >= 1, with s_ij = Ybar dX fixed.
  Shifting column j by -s_ij makes the union 1-separated, so **two columns never beat density 1.** That is why
  the ring plus one and the two-group pinwheel only gain lower-order terms.

## 3. Holonomy: three and four columns

For three or more columns the shifts s_ij are not a coboundary. The sum s_01 + s_12 + s_20 equals minus the signed
area of the triangle of column positions (X_i, Y_i). That is the Heisenberg holonomy, and it is what lets more
columns fit.

Take common spacing sigma and phases Phi_k (column k has B in sigma Z + Phi_k). Write r_ij = Phi_j - Phi_i - s_ij.
The cross condition is

    dist(r_ij, sigma Z) * cos(theta_ij) >= 1,     cos(theta_ij) = |dX| / sqrt(dX^2 + dY^2).

**Four columns in a zigzag.** Take X = 0, h, 2h, 3h and Y = 0, r, 0, r.
- Every one of the four triangles has area exactly hr.
- Choose hr = sigma/2 and Phi_j = s_0j + sigma/2. Then every r_ij is sigma/2 mod sigma. (We checked all six
  pairs by hand: r_12 = -sigma/2, r_13 = -3 sigma/2, r_23 = -sigma/2.)
- With rho = r/h, cos(theta) >= 1/sqrt(1 + rho^2). So sigma = 2 sqrt(1 + rho^2) satisfies every constraint.

The density is 4/sigma = **2 / sqrt(1 + rho^2) -> 2** as rho -> 0. The span 3h grows like rho^(-1/2) in the scaled
units, so it is still o(1) physically as tau -> 0.

Three columns (X = 0, h, 2h; Y = 0, r, 0) give density 1.5/sqrt(1 + rho^2).

## 4. Back on the sphere (where the error terms live)

Columns at nonzero latitude and small tilt converge toward the axis. A coaxial ring tangent at latitude a with
tilt psi has waist radius cos(a) sin(psi) / sqrt(sin^2 psi + cos^2 psi sin^2 a). So the rings are given a common
tilt psi0 >> a, which costs a factor cos(psi0) in the number of lines per ring (n = 2 pi cos(psi0) / (sigma tau)).

With psi0 -> 0 slowly (for example psi0 = tau^(1/4)), the derivation suggests

    liminf N tau_N / (2 pi) >= 2,   i.e.   liminf N R_N >= 2 pi   (heuristic; the ring gives pi).

This is **not a proof**. Making it one needs explicit bounds on the dropped terms (relative size O(lambda * span),
O(span^2 lambda^2 / psi0^2) and O(psi0^2)) and a check that no pair is close far from the sphere. The study tests the
prediction at finite N with exact certificates.

## 5. What this would mean, and the open part

- If the finite-N certificates show N tau / (2 pi) well above 1 (say 1.3-1.6 at N in the thousands), the ring is
  not asymptotically optimal. Nobody has published such a construction as far as we can find (searched 2026-12-16:
  arXiv 2610.13972v2, 2611.00251v1, Ogievetsky-Shlosman's papers, web and arXiv searches for asymptotic
  constructions).
- **The open part is Glazyrin's question.** Is the best density of the scaled Heisenberg model finite?
  - In the common-spacing ansatz, K columns give at most K/2.
  - K = 4 reaches 2 by exact half-phases.
  - For K = 5 exact half-phases are impossible. Every triangle would need area = sigma/2 mod sigma, and the Plücker
    relation for the 4x4 area matrix forces an odd number divided by 4 to vanish.
  - Approximate solutions with large spans are not ruled out by this argument.
  - If some family of configurations has density growing with K, then N R_N is unbounded. Part A of the study
    searches K = 5..8 for exactly that signal.
