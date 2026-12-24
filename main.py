import os
import sys
sys.setrecursionlimit(10000)

BIT = [1 << i for i in range(64)]


def solve_instance(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = list({m for m in masks if m})
    if full in masks:
        return 1
    # Remove dominated subsets: only a strictly larger subset can dominate
    # another (equal-size domination would be a duplicate, already removed).
    masks.sort(key=int.bit_count, reverse=True)
    kept = []
    kept_sizes = []
    for m in masks:
        sz = m.bit_count()
        dominated = False
        for k, ksz in zip(kept, kept_sizes):
            if ksz > sz and m & ~k == 0:
                dominated = True
                break
        if not dominated:
            kept.append(m)
            kept_sizes.append(sz)
    masks = kept

    # Renumber elements rarest-first (ties: larger conflict set first), so
    # the least significant uncovered bit is the best branching element and
    # the packing bound below picks rare elements first.
    freq0 = [0] * U
    conf0 = [0] * U
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            freq0[e] += 1
            conf0[e] |= m
            mm ^= b
    order = sorted(range(U), key=lambda e: (freq0[e], -conf0[e].bit_count()))
    pos_of = [0] * U
    for i, e in enumerate(order):
        pos_of[e] = i
    renumbered = []
    for m in masks:
        nm = 0
        mm = m
        while mm:
            b = mm & -mm
            nm |= BIT[pos_of[b.bit_length() - 1]]
            mm ^= b
        renumbered.append(nm)
    masks = renumbered
    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    maxsize = sizes[0]

    coverers = [[] for _ in range(U)]
    for i, m in enumerate(masks):
        mm = m
        while mm:
            b = mm & -mm
            coverers[b.bit_length() - 1].append(i)
            mm ^= b
    # conf[e]: every element that shares a subset with e
    conf = [0] * U
    for e in range(U):
        c = 0
        for i in coverers[e]:
            c |= masks[i]
        conf[e] = c

    # Greedy upper bound.
    uncovered = full
    ub = 0
    while uncovered:
        best = 0
        best_gain = -1
        for m in masks:
            g = (m & uncovered).bit_count()
            if g > best_gain:
                best_gain = g
                best = m
        uncovered &= ~best
        ub += 1

    # Lower bounds: the largest subset sizes must add up to U, and a packing
    # (elements no two of which share a subset) needs one subset per element.
    lb = (U + maxsize - 1) // maxsize
    s = 0
    for i, sz in enumerate(sizes):
        s += sz
        if s >= U:
            if i + 1 > lb:
                lb = i + 1
            break
    for rev in (False, True):
        u = full
        cnt = 0
        while u:
            b = BIT[u.bit_length() - 1] if rev else (u & -u)
            cnt += 1
            u &= ~conf[b.bit_length() - 1]
        if cnt > lb:
            lb = cnt
    if lb >= ub:
        return ub

    prefix = [0]
    for sz in sizes:
        prefix.append(prefix[-1] + sz)
    cand_by_bit = {BIT[e]: tuple(masks[i] for i in coverers[e]) for e in range(U)}
    conf_by_bit = {BIT[e]: conf[e] for e in range(U)}

    # Beam search for a better upper bound: keep the states with the fewest
    # uncovered elements at each depth, branching on subsets that cover the
    # rarest uncovered element. A tighter ub saves the exact search from
    # having to find an optimal cover by depth-first wandering.
    if ub > lb:
        width = 16 if ub - lb <= 1 else (32 if ub - lb == 2 else 64)
        level = {full}
        steps = 0
        while level and steps < ub - 1:
            nxt = set()
            for u in level:
                for m in cand_by_bit[u & -u]:
                    nxt.add(u & ~m)
            steps += 1
            if 0 in nxt:
                ub = steps
                break
            if len(nxt) > width:
                nxt = set(sorted(nxt, key=int.bit_count)[:width])
            level = nxt
        if ub <= lb:
            return ub

    memo = {}

    def dfs(uncovered, budget):
        # Can `uncovered` be covered with at most `budget` subsets?
        if not uncovered:
            return True
        if budget == 1:
            for m in cand_by_bit[uncovered & -uncovered]:
                if uncovered & ~m == 0:
                    return True
            return False
        if uncovered.bit_count() > prefix[budget]:
            return False
        seen = memo.get(uncovered)
        if seen is not None and seen >= budget:
            return False
        # Packing bound, rare elements first; if it is tight, try the
        # reverse order too.
        u = uncovered
        cnt = 0
        while u:
            b = u & -u
            cnt += 1
            if cnt > budget:
                memo[uncovered] = budget
                return False
            u &= ~conf_by_bit[b]
        if cnt == budget:
            u = uncovered
            cnt = 0
            while u:
                b = BIT[u.bit_length() - 1]
                cnt += 1
                if cnt > budget:
                    memo[uncovered] = budget
                    return False
                u &= ~conf_by_bit[b]
        cands = cand_by_bit[uncovered & -uncovered]
        if budget == 2:
            for m in cands:
                rest = uncovered & ~m
                if not rest:
                    return True
                if rest.bit_count() > maxsize:
                    continue
                for m2 in cand_by_bit[rest & -rest]:
                    if rest & ~m2 == 0:
                        return True
            memo[uncovered] = budget
            return False
        # Branch on the subsets covering the rarest uncovered element.
        for m in cands:
            if dfs(uncovered & ~m, budget - 1):
                return True
        if memo.get(uncovered, -1) < budget:
            memo[uncovered] = budget
        return False

    # Branch and bound from above: look for a cover smaller than ub; each
    # success tightens ub, and the final failed search proves optimality.
    while ub > lb:
        if dfs(full, ub - 1):
            ub -= 1
        else:
            break
    return ub


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for fn in os.listdir(in_dir):
        if fn.endswith(".in"):
            name = fn
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        U = nums[pos]
        M = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(M):
            k = nums[pos]
            pos += 1
            m = 0
            for _ in range(k):
                m |= BIT[nums[pos]]
                pos += 1
            masks.append(m)
        out_lines.append(str(solve_instance(U, masks)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
