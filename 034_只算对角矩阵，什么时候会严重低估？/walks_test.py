"""Exhaustive integer tests for steps 1 and d modulo k, 3 <= k <= 12.

Cycles are counted once modulo choice of starting position, not modulo
translation or reversal. Testing all cycles, pairs and triples in the full
graph also tests those retained after deleting any subset of observation arcs.
"""
from collections import Counter
from dataclasses import dataclass
from itertools import combinations
import json


counts = Counter()
errors = {}
maxima = Counter()


def upper(label, lhs, rhs):
    excess = lhs - rhs
    if excess > 0:
        raise AssertionError((label, lhs, rhs))
    errors[label] = max(errors.get(label, 0), excess)
    counts["comparisons"] += 1


def equal(label, lhs, rhs):
    upper(label, abs(lhs-rhs), 0)


def require(condition, label):
    if not condition:
        raise AssertionError(label)
    counts[label] += 1


def first_bit(mask):
    return (mask & -mask).bit_length()-1


@dataclass(frozen=True)
class Cycle:
    vertices: tuple
    mask: int
    p: int
    w: int

    def rotate(self, start):
        j = self.vertices.index(start)
        return self.vertices[j:] + self.vertices[:j]


def cycles(k, d):
    """Depth first search with the smallest vertex fixed as the root."""
    def extend(path, mask, p, distance):
        for step in (1, d):
            v = (path[-1]+step) % k
            next_p = p + (step == d)
            if v == path[0]:
                equal("closed_distance_mod_k", (distance+step) % k, 0)
                yield Cycle(path, mask, next_p, (distance+step)//k)
            elif v > path[0] and not (mask & (1 << v)):
                yield from extend(path+(v,), mask | (1 << v), next_p, distance+step)

    for root in range(k):
        yield from extend((root,), 1 << root, 0, 0)


def independent_census(k, d, found):
    """Count simple step words rooted at zero without the DFS.

    A simple cycle of length l has l root choices. By translation symmetry
    the number of rooted words at all vertices is k times the count at zero.
    """
    rooted = Counter()
    for length in range(2, k+1):
        for word in range(1 << length):
            p = word.bit_count()
            distance = length + (d-1)*p
            if distance % k:
                continue
            prefixes = {(j+(d-1)*(word & ((1 << j)-1)).bit_count()) % k
                        for j in range(length)}
            if len(prefixes) == length:
                rooted[length, p, distance//k] += k
    dfs = Counter()
    for c in found:
        dfs[len(c.vertices), c.p, c.w] += len(c.vertices)
    require(rooted == dfs, "independent_census_matches")


def validate_walk(k, d, path, p, w):
    steps = [(v-u) % k for u, v in zip(path, path[1:]+path[:1])]
    require(set(steps) <= {1, d}, "valid_walk_steps")
    equal("walk_observations", steps.count(d), p)
    equal("walk_distance", sum(steps), k*w)


def test_joins(k, d, low, high):
    counts["graphs_with_both_signs"] += 1
    for a in low:
        for b in high:
            common = a.mask & b.mask
            require(common != 0, "mixed_pair_intersections")
            start = first_bit(common)
            copies_a, copies_b = b.p-2*b.w, 2*a.w-a.p
            walk = a.rotate(start)*copies_a + b.rotate(start)*copies_b
            w = copies_a*a.w + copies_b*b.w
            p = copies_a*a.p + copies_b*b.p
            equal("balance", p, 2*w)
            equal("determinant_identity", k*w,
                  len(a.vertices)*b.p-len(b.vertices)*a.p)
            upper("positive_winding", 1, w)
            upper("winding_at_most_k", w, k)
            upper("edge_count_bound", len(walk), 3*k*k)
            upper("distance_bound", k*w, k*k)
            validate_walk(k, d, walk, p, w)
            counts["balanced_walks"] += 1
            maxima["balanced_edge_count"] = max(maxima["balanced_edge_count"], len(walk))
            maxima["balanced_distance"] = max(maxima["balanced_distance"], k*w)
            maxima["balanced_winding"] = max(maxima["balanced_winding"], w)
            mask = sum(1 << v for v in set(walk))
            equal("join_vertex_union", mask, a.mask | b.mask)
            for c in low:
                intersection = mask & c.mask
                require(intersection != 0, "low_cycle_walk_intersections")
                # Deterministic extra rotation checks, including different basepoints.
                if counts["low_cycle_walk_intersections"] % 101 == 1:
                    v = first_bit(intersection)
                    j = walk.index(v)
                    joined = walk[j:] + walk[:j] + c.rotate(v)
                    validate_walk(k, d, joined, p+c.p, w+c.w)
                    counts["extra_rotated_joins"] += 1


def exercise(k, d):
    found = list(cycles(k, d))
    independent_census(k, d, found)
    require(len(set(c.vertices for c in found)) == len(found), "unique_cycle_lists")
    low = [c for c in found if c.p < 2*c.w]
    high = [c for c in found if c.p > 2*c.w]
    counts["graphs"] += 1
    counts["simple_cycles"] += len(found)
    counts["p_below_2w"] += len(low)
    counts["p_above_2w"] += len(high)
    counts["p_equal_2w"] += len(found)-len(low)-len(high)
    maxima["cycles_in_one_graph"] = max(maxima["cycles_in_one_graph"], len(found))
    for c in found:
        equal("cycle_step_identity", len(c.vertices)+(d-1)*c.p, k*c.w)
        equal("cycle_simple", c.mask.bit_count(), len(c.vertices))
    for a, b in combinations(found, 2):
        counts["unordered_distinct_pairs"] += 1
        if not (a.mask & b.mask):
            equal("disjoint_ratios", a.p*b.w, b.p*a.w)
            counts["disjoint_pairs"] += 1
    if 2*d <= k+1:
        counts["graphs_short_steps"] += 1
        for a in low:
            upper("low_cycle_strict_majority", k+1, 2*len(a.vertices))
            counts["low_strict_majorities"] += 1
            for b in found:
                if a is not b:
                    require((a.mask & b.mask) != 0, "low_other_cycle_intersections")
    else:
        # These witnesses use only the two specified observation arcs.
        witnesses = []
        for root in (0, d-1):
            path = (root,) + tuple((root+j) % k for j in range(d, k))
            matches = [c for c in found if c.p == c.w == 1
                       and root in c.vertices and c.rotate(root) == path]
            equal("specified_witness_unique", len(matches), 1)
            witnesses.append(matches[0])
        require(witnesses[0].mask & witnesses[1].mask == 0, "graphs_disjoint_witnesses")
    if low and high:
        test_joins(k, d, low, high)


if __name__ == "__main__":
    for k in range(3, 13):
        for d in range(2, k):
            exercise(k, d)
    print(json.dumps(dict(status="pass", tolerance=0, method="exhaustive integers",
                          k_min=3, k_max=12, counts=counts, maxima=maxima,
                          max_absolute_or_excess=errors), sort_keys=True, indent=2))
