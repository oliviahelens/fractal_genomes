"""Where did regulator copies arise? Gene trees, duplications and their lineages.

Per regulator subclade (genomes only; transcriptome isoforms would look like duplications):
  1. all copies -> MAFFT -> trimAl -gappyout -> FastTree (LG+Gamma, SH-like supports);
  2. root at the edge that minimises species-overlap duplications;
  3. duplication = node whose two child clades share species; support = min SH-like support
     of its internal child edges; each duplication is placed at the LCA of its species in the
     species tree (where it happened, at the latest);
  4. for a trait, a duplication counts as "in a trait lineage" if most species with a known
     state below that species-tree node have state 1. Observed vs the trait's matched null traits
     (results/branch_tests/<trait>/null_traits.npz) for: supported duplications (SH >= 0.9), those
     shared by >= 2 species (not species-specific), and distinct plant families involved.
Outputs: results/duplications/{<trait>/<subclade>.dups.tsv, enrichment_<trait>.tsv},
         data/work/dup_trees/<subclade>/{aln.fa, tree.nwk}
Usage: python3 19_duplication_trees.py <trait> [subclade ...]   (default: all subclades)
"""
import pathlib, sys, subprocess, re, collections
import numpy as np, pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN = pathlib.Path("/home/user/tools/env/bin")
WT = ROOT / "data/work/dup_trees"; WT.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results/duplications"; RES.mkdir(parents=True, exist_ok=True)
TRAIT = sys.argv[1] if len(sys.argv) > 1 else "dissected_angio"
MIN_SUPPORT = 0.9


def parse_newick(s):
    s = s.strip().rstrip(";")
    nodes, stack, cur = [], [], None
    tok = re.compile(r"\(|\)|,|:[^,();]+|[^,():;]+")
    new = lambda p: (nodes.append({"parent": p, "children": [], "length": 0.0, "label": None}), len(nodes) - 1)[1]
    root = new(-1); cur = root
    for m in tok.finditer(s):
        t = m.group()
        if t == "(":
            c = new(cur); nodes[cur]["children"].append(c); stack.append(cur); cur = c
        elif t == ",":
            p = stack[-1]; c = new(p); nodes[p]["children"].append(c); cur = c
        elif t == ")":
            cur = stack.pop()
        elif t.startswith(":"):
            nodes[cur]["length"] = float(t[1:])
        else:
            nodes[cur]["label"] = t
    return nodes


# ---------------- species tree, traits ----------------
z = np.load(ROOT / f"results/branch_tests/{TRAIT}/null_traits.npz")
species = list(z["species"]); six = {s: i for i, s in enumerate(species)}
obs, null = z["observed"], z["null"]
st = pd.read_csv(ROOT / "data/processed/species_table.tsv", sep="\t").set_index("sp")
genome = set(s for s in species if st.loc[s, "data_type"] == "genome")
sp_nodes = parse_newick((ROOT / "results/rer_expanded/master_topology.nwk").read_text())
sp_mask = [0] * len(sp_nodes)
for i in range(len(sp_nodes) - 1, -1, -1):
    nd = sp_nodes[i]
    if not nd["children"] and nd["label"] in six: sp_mask[i] = 1 << six[nd["label"]]
    for c in nd["children"]: sp_mask[i] |= sp_mask[c]
leaf_of = {nd["label"]: i for i, nd in enumerate(sp_nodes) if not nd["children"]}


def lca(mask):
    i = leaf_of[species[(mask & -mask).bit_length() - 1]]
    while sp_mask[i] & mask != mask: i = sp_nodes[i]["parent"]
    return i


def bits(mask):
    return [k for k in range(mask.bit_length()) if mask >> k & 1]


# ---------------- gene tree per subclade ----------------
def build_tree(sub, mem):
    d = WT / sub; d.mkdir(exist_ok=True)
    if (d / "tree.nwk").exists(): return d
    with open(d / "in.fa", "w") as fh:
        for i, (s, q) in enumerate(zip(mem.sp, mem.seq)): fh.write(f">{s}|{i}\n{q}\n")
    with open(d / "raw.aln", "w") as fo:
        subprocess.run([BIN / "mafft", "--auto", "--thread", "4", "--quiet", d / "in.fa"], stdout=fo, check=True)
    subprocess.run([BIN / "trimal", "-in", d / "raw.aln", "-out", d / "aln.fa", "-gappyout"], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    with open(d / "tree.nwk", "w") as fo:
        subprocess.run([BIN / "FastTreeMP", "-lg", "-gamma", "-quiet", "-nopr", d / "aln.fa"], stdout=fo,
                       stderr=subprocess.DEVNULL, check=True)
    (d / "in.fa").unlink(); (d / "raw.aln").unlink()
    return d


def duplications(tree_path):
    nodes = parse_newick(tree_path.read_text())
    n = len(nodes)
    adj = [[] for _ in range(n)]; sup = {}
    for i, nd in enumerate(nodes):
        if nd["parent"] >= 0:
            p = nd["parent"]; adj[i].append(p); adj[p].append(i)
            s = float(nd["label"]) if nd["children"] and nd["label"] else 1.0
            sup[(i, p)] = sup[(p, i)] = s
    leafsp = {i: six[nd["label"].split("|")[0]] for i, nd in enumerate(nodes) if not nd["children"]}
    # species on each side of every edge, from the FastTree rooting (node 0):
    # down[u] = species in u's subtree; up[u] = species outside it.  M[(v, w)] = species on w's side seen from v
    down, up = [0] * n, [0] * n
    for u in range(n - 1, -1, -1):  # children have larger indices than parents
        if u in leafsp: down[u] = 1 << leafsp[u]
        for c in nodes[u]["children"]: down[u] |= down[c]
    for u in range(n):
        ch = nodes[u]["children"]
        for i, c in enumerate(ch):
            m = up[u]
            for j, c2 in enumerate(ch):
                if j != i: m |= down[c2]
            up[c] = m
    M = {}
    for u in range(1, n):
        p = nodes[u]["parent"]; M[(p, u)] = down[u]; M[(u, p)] = up[u]

    def dup_dir(v, p):
        """v is a duplication when its parent is p."""
        ch = [w for w in adj[v] if w != p]
        if len(ch) < 2: return 0
        ms = [M[(v, w)] for w in ch]
        acc, dup = 0, 0
        for m in ms:
            if acc & m: dup = 1
            acc |= m
        return dup

    def root_dup(a, b):
        return 1 if M[(a, b)] & M[(b, a)] else 0
    # total duplications for a start root edge, then reroot along edges (only the node between changes)
    edges = [(i, nodes[i]["parent"]) for i in range(n) if nodes[i]["parent"] >= 0]
    a0, b0 = edges[0]

    def total_for(a, b):
        tot = root_dup(a, b)
        for s0, t0 in [(a, b), (b, a)]:
            stack = [(s0, t0)]
            while stack:
                v, p = stack.pop(); tot += dup_dir(v, p)
                for w in adj[v]:
                    if w != p: stack.append((w, v))
        return tot
    T = {(a0, b0): total_for(a0, b0)}
    # walk: from edge (a,b) to (b,c): total += -dup_dir(b, a) + dup_dir(b, c) - root(a,b) + root(b,c)
    stack = [(a0, b0), (b0, a0)]
    T[(b0, a0)] = T[(a0, b0)]
    while stack:
        a, b = stack.pop()
        for c in adj[b]:
            if c == a or (b, c) in T: continue
            T[(b, c)] = T[(a, b)] - dup_dir(b, a) + dup_dir(b, c) - root_dup(a, b) + root_dup(b, c)
            T[(c, b)] = T[(b, c)]; stack.append((b, c))
    best = min(T.values())

    def dups_for_root(a, b):
        out, loss = [], 0
        if root_dup(a, b):
            out.append((M[(a, b)] | M[(b, a)], M[(a, b)] & M[(b, a)], min(sup[(a, b)], 1.0), "root"))
            allm = M[(a, b)] | M[(b, a)]
            loss += sum(bin(allm & ~x).count("1") for x in (M[(a, b)], M[(b, a)]))
        for s0, t0 in [(a, b), (b, a)]:
            stack = [(s0, t0)]
            while stack:
                v, p = stack.pop()
                ch = [w for w in adj[v] if w != p]
                if dup_dir(v, p):
                    allm = 0
                    for w in ch: allm |= M[(v, w)]
                    ov = 0; acc = 0
                    for w in ch: ov |= acc & M[(v, w)]; acc |= M[(v, w)]
                    sp_ = min([sup[(v, w)] for w in ch if w not in leafsp] or [1.0])
                    out.append((allm, ov, sp_, v))
                    loss += sum(bin(allm & ~M[(v, w)]).count("1") for w in ch)  # species missing from a copy
                for w in ch: stack.append((w, v))
        return out, loss
    # among minimum-duplication roots, take the one implying the fewest losses (then the most balanced)
    cands = [e for e in T if T[e] == best and e[0] < e[1]][:300]
    scored = []
    for e in cands:
        dl, loss = dups_for_root(*e)
        bal = abs(bin(M[e]).count("1") - bin(M[(e[1], e[0])]).count("1"))
        scored.append((loss, bal, e, dl))
    loss, _, (a, b), dups = min(scored, key=lambda x: (x[0], x[1]))
    return dups, best, len(leafsp)


def state_of(mask, lab):
    k = [lab[i] for i in bits(mask) if lab[i] >= 0]
    return np.nan if not k else float(np.mean(k) > 0.5)


mem = pd.read_csv(ROOT / "data/work/regulators/members_subclade.tsv", sep="\t")
mem = mem[mem.sp.isin(genome)]
subs = sys.argv[2:] or sorted(mem.subclade.unique())
rows = []
for sub in subs:
    m = mem[mem.subclade == sub].reset_index(drop=True)
    if m.sp.nunique() < 30: continue
    d = build_tree(sub, m)
    dups, ndup, ntip = duplications(d / "tree.nwk")
    recs, clades = [], []
    for allm, ov, s, _ in dups:
        node = lca(allm); clade = sp_mask[node]
        recs.append({"support": s, "n_species_with_both": bin(ov).count("1"), "lca_size": bin(clade).count("1"),
                     "lca_species": ",".join(species[i] for i in bits(clade)[:6]) + ("..." if bin(clade).count("1") > 6 else ""),
                     "lca_families": ",".join(sorted({str(st.loc[species[i], "family"]) for i in bits(clade)}))[:200],
                     "state_obs": state_of(clade, obs), "lca_members": ",".join(species[i] for i in bits(clade))}); clades.append(clade)
    D = pd.DataFrame(recs)
    (RES / TRAIT).mkdir(exist_ok=True)
    D.to_csv(RES / TRAIT / f"{sub}.dups.tsv", sep="\t", index=False)  # state_obs depends on the trait
    keep = (D.support >= MIN_SUPPORT).values
    good = D[keep]; good_clades = [c for c, k in zip(clades, keep) if k]
    fam_of = lambda c: st.loc[species[(c & -c).bit_length() - 1], "family"]  # family of the clade (first species)

    def stats_for(lab):
        hit = [c for c in good_clades if state_of(c, lab) == 1]
        return (len(hit), sum(bin(c).count("1") >= 2 for c in hit), len({fam_of(c) for c in hit}))
    o = stats_for(obs); nl = np.array([stats_for(lab) for lab in null])
    row = [sub, ntip, len(D), len(good)]
    for k, name in enumerate(["all", "shared", "families"]):
        row += [o[k], nl[:, k].mean(), (1 + (nl[:, k] >= o[k]).sum()) / (len(nl) + 1)]
    rows.append(row)
    print(sub, ntip, "tips;", len(good), "supported dups; in trait lineages", o, "null", nl.mean(0).round(1), flush=True)
E = pd.DataFrame(rows, columns=["subclade", "genome_copies", "duplications", "supported",
                                "dups_in_trait", "null_dups", "p_dups", "shared_in_trait", "null_shared", "p_shared",
                                "families_in_trait", "null_families", "p_families"]).sort_values("p_dups")
E.to_csv(RES / f"enrichment_{TRAIT}.tsv", sep="\t", index=False)
print(E.round(3).to_string(index=False))
