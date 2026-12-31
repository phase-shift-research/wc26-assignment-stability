import itertools
import json
import random
from collections import deque
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT_DIR = ROOT / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

GROUPS = "ABCDEFGHIJKL"
SLOTS = ["1A", "1B", "1D", "1E", "1G", "1I", "1K", "1L"]
ALLOWED = {
    "1A": set("CEFHI"),
    "1B": set("EFGIJ"),
    "1D": set("BEFIJ"),
    "1E": set("ABCDF"),
    "1G": set("AEHIJ"),
    "1I": set("CDFGH"),
    "1K": set("DEIJL"),
    "1L": set("EHIJK"),
}

def enum_impl_a(qual_set):
    """Impl A: Slot-driven DFS returning set of 8-tuples (group assigned to each slot in SLOTS)."""
    res = set()
    used = set()
    cur = [None] * 8
    cands = [sorted(ALLOWED[s] & qual_set) for s in SLOTS]
    def dfs(i):
        if i == 8:
            res.add(tuple(cur))
            return
        for g in cands[i]:
            if g not in used:
                used.add(g)
                cur[i] = g
                dfs(i + 1)
                used.remove(g)
    dfs(0)
    return res

def enum_impl_b(qual_set):
    """Impl B: Group-driven DFS returning set of 8-tuples."""
    qlist = sorted(qual_set)
    slot_for_g = [[i for i, s in enumerate(SLOTS) if g in ALLOWED[s]] for g in qlist]
    res = set()
    used = [False] * 8
    cur = [None] * 8
    def dfs(gi):
        if gi == 8:
            res.add(tuple(cur))
            return
        g = qlist[gi]
        for si in slot_for_g[gi]:
            if not used[si]:
                used[si] = True
                cur[si] = g
                dfs(gi + 1)
                used[si] = False
    dfs(0)
    return res

def hamming(t1, t2):
    return sum(1 for a, b in zip(t1, t2) if a != b)

def ac_prune(domains, adj, k_max):
    """Simultaneous arc-consistency pruning for max Hamming distance <= k_max."""
    dom = {p: list(ds) for p, ds in domains.items()}
    rounds = []
    while True:
        removed_total = 0
        new_dom = {}
        empty_count = 0
        for p, ds in dom.items():
            keep = []
            nbs = adj[p]
            for a in ds:
                ok = True
                for q in nbs:
                    dq = dom[q]
                    if not dq or not any(hamming(a, b) <= k_max for b in dq):
                        ok = False
                        break
                if ok:
                    keep.append(a)
                else:
                    removed_total += 1
            new_dom[p] = keep
            if not keep:
                empty_count += 1
        dom = new_dom
        rounds.append({"removed": removed_total, "empty_patterns": empty_count, "remaining_assigns": sum(len(v) for v in dom.values())})
        if removed_total == 0 or empty_count > 0:
            break
    return dom, rounds, (empty_count == 0)

def ac_prune_seq(domains, adj, k_max):
    """Sequential queue-based AC-3 pruning (independent check for lower bound)."""
    dom = {p: set(ds) for p, ds in domains.items()}
    q = deque(dom.keys())
    in_q = set(dom.keys())
    while q:
        p = q.popleft()
        in_q.remove(p)
        to_rem = set()
        for a in dom[p]:
            for nb in adj[p]:
                if not any(hamming(a, b) <= k_max for b in dom[nb]):
                    to_rem.add(a)
                    break
        if to_rem:
            dom[p] -= to_rem
            if not dom[p]:
                return False, p
            for nb in adj[p]:
                if nb not in in_q:
                    q.append(nb)
                    in_q.add(nb)
    return True, None

def try_construct_table(patterns, domains, adj, k_max, seed=20261230, restarts=6, steps_per_restart=12000):
    """Constructive randomized min-conflicts / greedy search for a global table with max edge distance <= k_max."""
    rng = random.Random(seed)
    # First check if a simple lexicographic/greedy choice already works for k_max=5
    if k_max >= 5:
        tbl = {p: sorted(domains[p])[0] for p in patterns}
        ok, max_d, _ = verify_table(patterns, tbl, adj, k_max)
        if ok:
            return tbl, max_d, "lex_min"

    best_tbl = None
    best_viol = 10**9
    for r in range(restarts):
        tbl = {p: rng.choice(domains[p]) for p in patterns}
        # Compute per-node violations
        def node_viol(p, a):
            return sum(1 for nb in adj[p] if hamming(a, tbl[nb]) > k_max)
        viols = {p: node_viol(p, tbl[p]) for p in patterns}
        total_viol = sum(viols.values()) // 2
        if total_viol < best_viol:
            best_viol = total_viol
            best_tbl = dict(tbl)
        if total_viol == 0:
            ok, max_d, _ = verify_table(patterns, tbl, adj, k_max)
            return tbl, max_d, f"min_conflicts_r{r}"

        for step in range(steps_per_restart):
            bad_nodes = [p for p in patterns if viols[p] > 0]
            if not bad_nodes:
                ok, max_d, _ = verify_table(patterns, tbl, adj, k_max)
                return tbl, max_d, f"min_conflicts_r{r}_s{step}"
            p = rng.choice(bad_nodes)
            cur_a = tbl[p]
            cur_v = viols[p]
            # Pick best assignment in domain[p] (with small random tie/walk)
            if rng.random() < 0.08:
                cand_a = rng.choice(domains[p])
                cand_v = node_viol(p, cand_a)
            else:
                best_v = cur_v + 1
                best_cs = []
                for a in domains[p]:
                    v = node_viol(p, a)
                    if v < best_v:
                        best_v = v
                        best_cs = [a]
                    elif v == best_v:
                        best_cs.append(a)
                cand_a = rng.choice(best_cs)
                cand_v = best_v
            if cand_a != cur_a:
                # Update affected neighbors
                tbl[p] = cand_a
                for nb in adj[p]:
                    old_bad = 1 if hamming(cur_a, tbl[nb]) > k_max else 0
                    new_bad = 1 if hamming(cand_a, tbl[nb]) > k_max else 0
                    delta = new_bad - old_bad
                    viols[nb] += delta
                total_viol += (cand_v - cur_v)
                viols[p] = cand_v
                if total_viol < best_viol:
                    best_viol = total_viol
                    best_tbl = dict(tbl)
    ok, max_d, _ = verify_table(patterns, best_tbl, adj, k_max)
    return best_tbl, max_d, f"incomplete_min_viol_{best_viol}"

def verify_table(patterns, tbl, adj, k_max):
    """Independent verifier for a fixed 495-row assignment table."""
    pat_set = set(patterns)
    if set(tbl.keys()) != pat_set:
        return False, -1, "pattern_set_mismatch"
    for p, a in tbl.items():
        if len(a) != 8:
            return False, -1, "bad_len"
        if set(a) != set(p):
            return False, -1, "wrong_qualifying_groups"
        for i, s in enumerate(SLOTS):
            if a[i] not in ALLOWED[s]:
                return False, -1, f"forbidden_pair_{s}_{a[i]}"
    max_d = 0
    edge_count = 0
    viol_edges = 0
    for p in patterns:
        for q in adj[p]:
            if p < q:
                edge_count += 1
                d = hamming(tbl[p], tbl[q])
                if d > max_d:
                    max_d = d
                if d > k_max:
                    viol_edges += 1
    if viol_edges > 0:
        return False, max_d, f"distance_exceeded_{viol_edges}_edges"
    return True, max_d, f"VALID_{edge_count}_edges"

def main():
    # 1. Enumerate all 495 patterns with two independent implementations
    patterns = ["".join(comb) for comb in itertools.combinations(GROUPS, 8)]
    assert len(patterns) == 495
    domains = {}
    total_assigns = 0
    enum_mismatches = 0
    for p in patterns:
        qs = set(p)
        da = enum_impl_a(qs)
        db = enum_impl_b(qs)
        if da != db:
            enum_mismatches += 1
        domains[p] = sorted(da)
        total_assigns += len(da)

    # 2. Build Johnson-graph adjacency (1 group swapped out, 1 swapped in)
    pat_sets = {p: set(p) for p in patterns}
    adj = {p: [] for p in patterns}
    edge_count = 0
    for i, p in enumerate(patterns):
        sp = pat_sets[p]
        for q in patterns[i + 1:]:
            if len(sp & pat_sets[q]) == 7:
                adj[p].append(q)
                adj[q].append(p)
                edge_count += 1
    assert edge_count == 7920

    # 3. Local best worst-case distance (pick a_p, then for each neighbor pick closest b_q)
    local_hist = {}
    for p in patterns:
        best_worst = 9
        for a in domains[p]:
            w = max(min(hamming(a, b) for b in domains[q]) for q in adj[p])
            if w < best_worst:
                best_worst = w
        local_hist[str(best_worst)] = local_hist.get(str(best_worst), 0) + 1

    # 4. AC pruning lower bound checks for k=3 and k=4
    dom3, rounds3, ok3_sim = ac_prune(domains, adj, 3)
    ok3_seq, empty_p3 = ac_prune_seq(domains, adj, 3)
    dom4, rounds4, ok4_sim = ac_prune(domains, adj, 4)
    ok4_seq, empty_p4 = ac_prune_seq(domains, adj, 4)

    # 5. Constructive table for k=5 (and attempt k=4!)
    tbl5, maxd5, method5 = try_construct_table(patterns, domains, adj, 5, seed=20261230, restarts=10, steps_per_restart=15000)
    v5_ok, v5_maxd, v5_msg = verify_table(patterns, tbl5, adj, 5)
    assert v5_ok, f"k=5 table failed: {v5_msg}"

    tbl4, maxd4, method4 = try_construct_table(patterns, domains, adj, 4, seed=20261231, restarts=8, steps_per_restart=25000)
    v4_ok, v4_maxd, v4_msg = verify_table(patterns, tbl4, adj, 4)

    # Save best verified table
    best_k = 4 if v4_ok else 5
    best_tbl = tbl4 if v4_ok else tbl5
    tbl_path = OUT_DIR / f"table_k{best_k}.json"
    with open(tbl_path, "w", encoding="utf-8") as f:
        json.dump({p: "".join(a) for p, a in best_tbl.items()}, f, indent=2)

    # 6. Negative controls on verifier (must all REJECT)
    neg = {}
    # (a) Missing pattern
    bad1 = dict(best_tbl)
    del bad1[patterns[0]]
    neg["missing_pattern"] = dict(zip(("accepted", "max_d", "reason"), verify_table(patterns, bad1, adj, best_k)))

    # (b) Forbidden pairing (swap two slots violating ALLOWED)
    bad2 = dict(best_tbl)
    p0 = patterns[0]
    a0 = list(bad2[p0])
    for i in range(8):
        for j in range(i + 1, 8):
            if a0[j] not in ALLOWED[SLOTS[i]] or a0[i] not in ALLOWED[SLOTS[j]]:
                a0[i], a0[j] = a0[j], a0[i]
                bad2[p0] = tuple(a0)
                break
        else:
            continue
        break
    neg["forbidden_pair"] = dict(zip(("accepted", "max_d", "reason"), verify_table(patterns, bad2, adj, best_k)))

    # (c) Exceed distance bound (verify best_tbl with stricter bound best_k - 1)
    neg["stricter_bound_rejected"] = dict(zip(("accepted", "max_d", "reason"), verify_table(patterns, best_tbl, adj, best_k - 1)))

    summary = {
        "n_patterns": len(patterns),
        "n_edges": edge_count,
        "total_legal_assignments": total_assigns,
        "enum_impl_a_b_mismatches": enum_mismatches,
        "local_best_worst_distance_hist": local_hist,
        "lower_bound_k3": {
            "ac_sim_feasible": ok3_sim,
            "ac_sim_rounds": rounds3,
            "ac_seq_feasible": ok3_seq,
            "ac_seq_first_empty": empty_p3,
        },
        "lower_bound_k4": {
            "ac_sim_feasible": ok4_sim,
            "ac_sim_rounds": rounds4,
            "ac_seq_feasible": ok4_seq,
            "ac_seq_first_empty": empty_p4,
        },
        "construction_k5": {
            "method": method5,
            "verified": v5_ok,
            "max_edge_distance": v5_maxd,
            "msg": v5_msg,
        },
        "construction_k4_attempt": {
            "method": method4,
            "verified": v4_ok,
            "max_edge_distance": v4_maxd,
            "msg": v4_msg,
        },
        "best_verified_upper_bound": best_k,
        "best_table_path": "results/" + tbl_path.name,
        "negative_controls": neg,
    }
    with open(OUT_DIR / "summary.json", "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print(json.dumps(summary, ensure_ascii=False, indent=2))

if __name__ == "__main__":
    main()
