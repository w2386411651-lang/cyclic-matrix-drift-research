"""Finite checks for allocation and the KKT comparison of truncated sums.

The optimization tests supply a primal point and a certificate of optimality.
Some tests use abstract nonincreasing rows. The four-vertex tests derive every
row from the same set of four segment spectra.
"""

from collections import Counter
from fractions import Fraction as F
from math import prod
import json
import os
import random

for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


SEED, TOL = 30123097, 1.e-8
rng = random.Random(SEED)
counts, errors = Counter(), {}


def upper(label, data, cap=0.):
    error = float(np.max(np.asarray(data) - cap, initial=0.))
    if not np.isfinite(error) or error > TOL:
        raise AssertionError((label, error))
    errors[label] = max(errors.get(label, 0.), error)
    counts["comparisons"] += 1


def exact(label, claim):
    if not claim:
        raise AssertionError(label)
    counts[label] += 1


def move(supply, demand):
    """A column can send fractions of its mass only to indices at its left."""
    rem = list(supply)
    n = len(rem)
    result = [[0 for _ in range(n)] for _ in range(n)]
    for i in range(n-1, -1, -1):
        need = demand[i]
        for j in range(i, n):
            if need <= 0:
                break
            if rem[j] > 0:
                use = min(need, rem[j])
                result[i][j] = use / supply[j]
                rem[j] -= use
                need -= use
        if isinstance(need, F):
            exact("exact_demands", need == 0)
        else:
            upper("unmet_demand", need)
    return result


def fraction_checks():
    # Here b_ij^2 = u_ij^p and s_j^q = product_i u_ij, exactly.
    for p in range(2, 8):
        for n in (1, 4, 11):
            for mode in ("zero", "split", "saturated"):
                u = [sorted((F(rng.randrange(1, 13), 12) for _ in range(n)),
                            reverse=True) for _ in range(p)]
                if mode == "zero":
                    u[0] = [F(0)]*n
                elif mode == "split" and n > 1:
                    u[-1][-1] = F(0)
                a = F(1, 200)
                supply = [a*prod(row[j] for row in u) for j in range(n)]
                demand = [F(0)]*n
                for j, mass in enumerate(supply):
                    v = F(rng.randrange(1, 10), 10) if mode == "split" else F(0)
                    demand[j] += (1-v)*mass
                    demand[j//2] += v*mass
                weights = move(supply, demand)
                for j in range(n):
                    exact("exact_column_caps", sum(row[j] for row in weights) <= 1)
                    exact("exact_no_right_move", all(row[j] == 0 for row in weights[j+1:]))
                rows = [[a*sum(weights[i][j]*row[j]**p for j in range(i, n))
                         for i in range(n)] for row in u]
                for i in range(n):
                    exact("exact_holder", prod(row[i] for row in rows) >= demand[i]**p)
                for m in range(n+1):
                    for before, after in zip(u, rows):
                        exact("exact_squares", sum(after[m:]) <= a*sum(v**p for v in before[m:]))
                counts["fraction_cases"] += 1


def tail(v):
    return np.r_[np.cumsum(v[::-1])[::-1], 0.]


def four_vertex(t, b, lam):
    # For k=4 and d=3 the four one-segment circles and one four-segment
    # circle are all the circles having an observed edge.
    n = len(t)
    a = (1-lam)/5
    mixed = np.prod(b, axis=0)**(1/3)
    source = a*mixed**1.5
    weights = np.array(move(source, t**1.5), dtype=float)
    upper("column_fractions", weights.sum(axis=0), 1.)
    upper("triangular_support", np.tril(weights, -1))
    extra = a*(b*b @ weights.T)
    upper("holder_mixed", t**6, np.prod(extra, axis=0))
    assigned = t[None, :]**2 + extra
    for old, add, total in zip(b*b, extra, assigned):
        upper("mixed_row_tails", tail(add), a*tail(old))
        upper("combined_row_tails", tail(total), tail(old))
    upper("all_single_caps", t**2, assigned)
    upper("all_mixed_caps", t**6, np.prod(assigned, axis=0))
    counts["four_vertex_transports"] += 1
    counts["transport_columns"] += n
    return np.vstack((b, mixed))


def certificate(n, positive, mode, lam, eta):
    # The zero suffix is removed before stationarity is tested. In a
    # dimension-zero positive part, the primal optimum is exactly zero.
    if mode == "four":
        q = np.array([2., 2., 2., 2., 1.5])
    elif mode == "single":
        q = np.array([2., 2., 2.])
    else:
        q = np.array([2., 2., 2., 4/3, 3/2, 8/5])
    num = len(q)
    unit = q == 2.
    a = np.where(unit, lam, (1-lam)/num)
    gamma = np.ones(num)
    for i in np.flatnonzero(~unit):
        gamma[i] = a[i]*(eta/num)**(q[i]/(q[i]-1))*eta*(q[i]-1)/(num*q[i])
    t = np.zeros(n)
    if positive:
        base = .7 if mode == "single" else (1-lam)/(2*num)
        t[:positive] = base*np.exp(-np.linspace(0., 4., positive))
    tpower = t[None, :]**q[:, None]
    beta = np.zeros((num, n))
    # Add exactly the missing marginal cost at each positive coordinate.
    # All earlier multipliers remain in force.
    for j in range(positive):
        if j:
            beta[:, j] = beta[:, j-1]
        grad = q*t[j]**(q-1)
        gap = 1 - beta[:, j] @ grad
        if mode == "four":
            selected = (0, 4)[(j//3) % 2]
        else:
            selected = (j + n) % num
        beta[selected, j] += gap/grad[selected]
    if 0 < positive < n:
        beta[:, positive:] = beta[:, positive-1, None]
    delta = np.diff(beta, axis=1, prepend=0.)
    upper("dual_nonnegative", -delta)
    upper("stationarity", np.abs(
        (beta[:, :positive]*q[:, None]*t[:positive]**(q[:, None]-1)).sum(axis=0) - 1))
    if mode == "four":
        # For the two active rows s_0^2=t^2/lambda and
        # s_4^(3/2)=t^(3/2)/a_4. The other three single rows can be slack.
        c = lam**(1/6)*(t/a[-1])**(2/3)
        if positive < n:
            c[positive:] = .5*c[positive-1] if positive else .5
        b = np.vstack((t/np.sqrt(lam), c, c, c))
        s = four_vertex(t, b, lam)
    else:
        powers = tpower/a[:, None]
        # On inactive boundaries introduce true slack by shifting a small
        # amount of the preceding square or q-th power toward the suffix.
        for i in range(num):
            for j in range(1, positive, 2):
                if delta[i, j] == 0:
                    moved = .2*(powers[i, j-1] - powers[i, j])
                    powers[i, j-1] -= moved
                    powers[i, j] += moved
        s = powers**(1/q[:, None])
    upper("decreasing_spectra", np.diff(s, axis=1))
    upper("spectral_range", s, 1.)
    measured = np.ones((num, n+1), dtype=bool)
    for i in range(num):
        for j in range(1, n):
            if unit[i] and j != positive and delta[i, j] == 0 and rng.random() < .8:
                measured[i, j] = False
    if mode != "four":
        # In some synthetic cases the optimizer genuinely violates an
        # unmeasured tail. Move mass across only that missing boundary.
        for i in np.flatnonzero(unit):
            for j in range(1, positive):
                if measured[i, j]:
                    continue
                p = s[i]**2
                left = (p[j-2] if j > 1 else 1.) - p[j-1]
                right = p[j] - (p[j+1] if j+1 < n else 0.)
                shift = .25*min(left, right)
                p[j-1] += shift
                p[j] -= shift
                s[i] = np.sqrt(p)
                break
        upper("decreasing_after_omission", np.diff(s, axis=1))
    counts["omitted_single_labels"] += int(np.sum(~measured))
    upper("unmeasured_multiplier", np.abs(delta[~measured[:, :-1]]))
    s_tail = np.array([tail(row**power) for row, power in zip(s, q)])
    t_tail = np.array([tail(row) for row in tpower])
    slack = a[:, None]*s_tail - t_tail
    counts["violated_only_when_omitted"] += int(np.sum(slack[~measured] < -1.e-12))
    upper("primal_feasible", -slack[measured])
    upper("complementarity", np.abs(slack[:, :-1]*delta))
    upper("primal_dual_gap", abs((delta*a[:, None]*s_tail[:, :-1]).sum()
                                 + (t - (beta*tpower).sum(axis=0)).sum() - t.sum()))
    # All zero suffixes here are forced by a measured zero tail.
    if positive < n:
        if not np.any(measured[:, positive] & (s_tail[:, positive] == 0)):
            raise AssertionError("missing zero tail")
        counts["zero_suffix"] += 1
    if not positive:
        counts["rank_zero"] += 1
    counts["kkt_cases"] += 1
    counts[mode] += 1
    # M is a decreasing function of u=exp(-x). Include the left endpoint
    # limit separately for a one-sided integral sum.
    small = max((t[positive-1] if positive else 1.)*1.e-6, 1.e-18)
    grid = np.unique(np.r_[np.geomspace(small, 1., 601), t[t > 0], s[s > 0]])
    h = np.empty((num, len(grid)))
    h0 = []
    for i in range(num):
        ranks = np.flatnonzero(measured[i])
        costs = ranks[:, None] + s_tail[i, ranks, None] / grid[None, :]**q[i]
        h[i] = np.min(costs, axis=0)
        h0.append(np.min(ranks[s_tail[i, ranks] == 0]))
    mvals = np.minimum(n, np.min(gamma[:, None]*h, axis=0))
    m0 = min(n, np.min(gamma*np.array(h0)))
    factor = 1/(lam*(1-eta)**2)
    bound = (2*factor+eta)*t.sum()
    riemann = np.r_[m0, mvals[:-1]] @ np.diff(np.r_[0., grid])
    upper("integral_upper_sum", riemann, bound)
    upper("M_monotone", np.diff(mvals))
    counts["thresholds"] += len(grid)
    first = np.searchsorted(-t, -grid, side="left")
    h2 = np.minimum(1., (t[:, None]/grid)**2).sum(axis=0)
    suffix = first >= positive
    upper("empty_or_zero_suffix", mvals[suffix], h2[suffix])
    counts["suffix_branch"] += int(suffix.sum())
    for j in range(positive):
        cols = np.flatnonzero((first == j) & (grid < 1))
        if not len(cols):
            continue
        contribution = (beta[:, j]*q)[:, None]*grid[cols]**(q[:, None]-1)
        upper("threshold_gradient", 1., contribution.sum(axis=0))
        single = contribution[unit].sum(axis=0) >= 1-eta
        chosen = np.argmax(np.where(unit[:, None], 0., contribution), axis=0)
        chosen[single] = -1
        for selected in np.unique(chosen):
            select = chosen == selected
            col = cols[select]
            u = grid[col]
            if selected == -1:
                active = np.argwhere((delta[:, :j+1] > 0) & unit[:, None])
                i, r = active[np.argmax(active[:, 1])]
                multiplier = 1/(1-eta)
                target = factor*h2[col]
                counts["single_branch"] += len(col)
            else:
                i = selected
                upper("mixed_gradient", eta/num, contribution[i, select])
                r = np.flatnonzero(delta[i, :j+1] > 0)[-1]
                multiplier = (num/eta)**(1/(q[i]-1))
                hq = np.minimum(1., (t[:, None]/u)**q[i]).sum(axis=0)
                target = multiplier**q[i]/a[i]*hq
                counts["mixed_branch"] += len(col)
            upper("active_rank_measured", int(not measured[i, r]))
            upper("last_active_cut", t[r:j, None], multiplier*u)
            upper("selected_H_comparison", h[i, col], target)
            upper("M_comparison", mvals[col], gamma[i]*target)


def main():
    fraction_checks()
    for lam, eta in ((.90, .08), (.98, .02)):
        for mode in ("single", "mixed", "four"):
            for n in (1, 9, 22):
                for positive in sorted({0, n//2, n}):
                    certificate(n, positive, mode, lam, eta)
    if min(counts[k] for k in ("single_branch", "mixed_branch", "rank_zero",
                               "omitted_single_labels", "violated_only_when_omitted")) <= 0:
        raise AssertionError("missing branch")
    print(json.dumps({
        "status": "pass", "counts": dict(counts), "seed": SEED, "tolerance": TOL,
        "max_absolute_or_excess": errors,
        "exact": "Fraction arithmetic for the allocation and the product inequality.",
        "numerical": "Primal-dual certificates, partial measurement sets, threshold "
                     "comparisons and upper integral sums. Four-vertex cases use k=4,d=3."
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
