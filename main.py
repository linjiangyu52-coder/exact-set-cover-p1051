"""Exact set cover, least CPU time.

Method, per instance:
  * elements are relabelled rarest-first, so the lowest set bit of the
    uncovered mask is always a rarest uncovered element;
  * dominated subsets (contained in another subset) are dropped;
  * lower bounds: a conflict-graph packing (elements no two of which
    share a subset) and a fractional packing from primal-dual weights
    (each subset's weights sum to at most 1, so the weights of the
    uncovered elements bound the subsets still needed);
  * upper bounds from a few greedy covers (plain, weighted, and two
    deterministically perturbed ones);
  * between the bounds, a decision search asks "coverable in k?" for
    k = lower bound, lower bound + 1, ... branching on the rarest
    uncovered element (sibling branches exclude earlier candidates,
    so no cover is searched twice), ordering candidates by weighted
    gain, pruning
    with both lower bounds and memoising uncovered masks that already
    failed with a given budget.

Reads /input/<id>.in and writes /output/<id>.out when the grader's
input directory holds a file; otherwise reads stdin and prints.
"""

import os
import sys


def solve_instance(u, masks):
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if u == 0:
        return 0

    # Dedupe, drop empty, drop dominated subsets.
    masks = list({m for m in masks if m})
    masks.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in masks:
        dominated = False
        for big in kept:
            if m & ~big == 0:
                dominated = True
                break
        if not dominated:
            kept.append(m)
    masks = kept
    if masks[0] == full:
        return 1

    # Relabel elements rarest-first: rarest element becomes bit 0.
    counts = [0] * u
    for m in masks:
        x = m
        while x:
            b = x & -x
            counts[b.bit_length() - 1] += 1
            x ^= b
    order = sorted(range(u), key=lambda e: counts[e])
    remap = [0] * u
    for new_pos, old in enumerate(order):
        remap[old] = 1 << new_pos
    relabelled = []
    for m in masks:
        nm = 0
        x = m
        while x:
            b = x & -x
            nm |= remap[b.bit_length() - 1]
            x ^= b
        relabelled.append(nm)
    masks = relabelled

    # Sets covering each element, and each element's conflict mask
    # (every element sharing a subset with it).
    covering = [[] for _ in range(u)]
    conflict = [0] * u
    for m in masks:
        x = m
        while x:
            b = x & -x
            e = b.bit_length() - 1
            covering[e].append(m)
            conflict[e] |= m
            x ^= b

    max_size = max(m.bit_count() for m in masks)

    # Primal-dual fractional packing weights, rarest element first:
    # raise each element's weight until some subset holding it is tight.
    weight = [0.0] * u
    slack = [1.0] * len(masks)
    mask_index = {m: i for i, m in enumerate(masks)}
    covering_idx = [
        [mask_index[m] for m in covering[e]] for e in range(u)
    ]
    for e in range(u):
        idxs = covering_idx[e]
        delta = min(slack[i] for i in idxs)
        if delta > 0.0:
            weight[e] = delta
            for i in idxs:
                slack[i] -= delta
    total_weight = sum(weight)

    def weight_of(mask):
        s = 0.0
        x = mask
        while x:
            b = x & -x
            s += weight[b.bit_length() - 1]
            x ^= b
        return s

    def packing(uncovered):
        """Greedy maximal set of pairwise-conflicting-free elements."""
        cnt = 0
        x = uncovered
        while x:
            b = x & -x
            cnt += 1
            x &= ~conflict[b.bit_length() - 1]
        return cnt

    # Greedy upper bounds: plain gain, weighted gain, perturbed gain.
    def greedy(mode, seed):
        uncovered = full
        chosen = 0
        state = seed
        while uncovered:
            best = None
            best_score = -1.0
            for m in masks:
                rest = m & uncovered
                if not rest:
                    continue
                if mode == 0:
                    score = rest.bit_count()
                elif mode == 1:
                    score = weight_of(rest)
                else:
                    state = (state * 1103515245 + 12345) & 0x7FFFFFFF
                    score = rest.bit_count() + (state % 1000) * 0.0004
                if score > best_score:
                    best_score = score
                    best = m
            uncovered &= ~best
            chosen += 1
        return chosen

    upper = greedy(0, 1)
    lower = packing(full)
    w_bound = int(total_weight + 0.999999)
    if w_bound > lower:
        lower = w_bound
    by_size = -(-u // max_size)
    if by_size > lower:
        lower = by_size
    if lower < upper:
        for mode, seed in ((1, 1), (2, 1234567), (2, 7654321)):
            cand = greedy(mode, seed)
            if cand < upper:
                upper = cand
                if upper <= lower:
                    break
    if lower >= upper:
        return upper

    failed = {}

    def decision(uncovered, budget, wsum, forbidden=0):
        if not uncovered:
            return True
        if budget == 0 or wsum > budget + 1e-9:
            return False
        key = (uncovered, forbidden)
        seen = failed.get(key)
        if seen is not None and seen >= budget:
            return False
        if uncovered.bit_count() > budget * max_size:
            failed[key] = budget
            return False
        if packing(uncovered) > budget:
            failed[key] = budget
            return False
        if budget == 1:
            for m in masks:
                if m & uncovered == uncovered:
                    return True
            failed[key] = budget
            return False
        # Rarest uncovered element = lowest set bit after relabelling.
        # Sibling branches exclude the candidates tried before them, so
        # no cover is ever searched twice in a different order.
        e = (uncovered & -uncovered).bit_length() - 1
        cand_idx = [i for i in covering_idx[e] if not (forbidden >> i) & 1]
        if not cand_idx:
            failed[key] = budget
            return False
        if len(cand_idx) == 1:
            m = masks[cand_idx[0]]
            return decision(
                uncovered & ~m, budget - 1,
                wsum - weight_of(m & uncovered), forbidden,
            )
        scored = []
        for i in cand_idx:
            m = masks[i]
            rest = m & uncovered
            scored.append((weight_of(rest), rest.bit_count(), m, rest, i))
        scored.sort(reverse=True)
        # Drop candidates dominated (on uncovered) by an earlier one.
        tried = []
        excluded = forbidden
        for wgain, gain, m, rest, i in scored:
            dominated = False
            for t in tried:
                if rest & ~t == 0:
                    dominated = True
                    break
            if dominated:
                excluded |= 1 << i
                continue
            tried.append(rest)
            if decision(uncovered & ~m, budget - 1, wsum - wgain, excluded):
                return True
            excluded |= 1 << i
        failed[key] = budget
        return False

    for k in range(lower, upper):
        if decision(full, k, total_weight):
            return k
    return upper


def solve(data):
    nums = iter(map(int, data.split()))
    try:
        t = next(nums)
    except StopIteration:
        return ""
    out = []
    for _ in range(t):
        u = next(nums)
        m = next(nums)
        masks = []
        for _ in range(m):
            k = next(nums)
            mask = 0
            for _ in range(k):
                mask |= 1 << next(nums)
            masks.append(mask)
        out.append(str(solve_instance(u, masks)))
    return "\n".join(out) + "\n"


def main():
    in_dir = "/input"
    names = []
    if os.path.isdir(in_dir):
        names = [n for n in sorted(os.listdir(in_dir)) if n.endswith(".in")]
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            result = solve(data)
            out_name = name[:-3] + ".out"
            with open(os.path.join("/output", out_name), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
