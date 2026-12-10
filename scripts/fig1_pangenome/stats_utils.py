"""Small exact/standard-library statistics shared by the Figure 1 control scripts (no scipy needed)."""
import math


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher p for [[a, b], [c, d]] from the hypergeometric distribution."""
    n1, n2, k = a + b, c + d, a + c
    n = n1 + n2

    def pmf(x):
        return math.comb(n1, x) * math.comb(n2, k - x) / math.comb(n, k)

    lo, hi = max(0, k - n2), min(k, n1)
    p_obs = pmf(a)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p_obs * (1 + 1e-9)))


def odds_ratio(a, b, c, d):
    """Odds ratio with a Woolf 95 % CI (0.5 added to every cell if any is zero)."""
    if min(a, b, c, d) == 0:
        a, b, c, d = a + .5, b + .5, c + .5, d + .5
    orr = (a / b) / (c / d)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return orr, math.exp(math.log(orr) - 1.96 * se), math.exp(math.log(orr) + 1.96 * se)


def bh(pvals):
    """Benjamini-Hochberg adjusted p-values."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj, prev = [0.0] * m, 1.0
    for rank, i in reversed(list(enumerate(order, start=1))):
        prev = min(prev, pvals[i] * m / rank)
        adj[i] = prev
    return adj


def cmh_tables(tables):
    """Cochran-Mantel-Haenszel test over 2x2 strata [[a, b], [c, d]] given as (a, b, c, d).
    Returns (Mantel-Haenszel OR, chi-square with continuity correction, p, strata used)."""
    num = den = obs = exp = var = 0.0
    used = 0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n < 2 or (a + b) == 0 or (c + d) == 0:
            continue
        used += 1
        num += a * d / n
        den += b * c / n
        obs += a
        exp += (a + b) * (a + c) / n
        var += (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
    if var == 0:
        return float("nan"), float("nan"), float("nan"), used
    chi2 = (abs(obs - exp) - 0.5) ** 2 / var
    return (num / den if den else float("inf")), chi2, math.erfc(math.sqrt(chi2 / 2)), used
