"""Per-column and per-residue variation over the MSTA, catalytic residues transferred from the reference.

    python scripts/03_analyze.py --component 2

Writes to data/c<K>/analysis/:
  column_metrics.tsv     one row per MSTA column: reference position, AA entropy, gap fraction,
                         FoldMason column LDDT, CA RMSF after superposition, catalytic role
  residue_deviation.tsv  one row per (structure, column): residue, ORF position, CA distance to the
                         column mean after superposition, pLDDT
  catalytic_calls.tsv    one row per centroid: residue at each catalytic column, the residue nearest
                         in space to each reference catalytic residue, HMM call, verdicts
  ref_<metric>.pdb       the reference with that metric written into the B-factor column
"""
import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio.PDB import PDBIO, PDBParser
from Bio.SVDSuperimposer import SVDSuperimposer

ROOT = Path(__file__).resolve().parent.parent
AA = set("ACDEFGHIKLMNPQRSTVWY")
MIN_CONSISTENCY = 0.8  # share of a row's MSTA residue pairs with the reference that the pairwise TM-align also
                       # makes (within 2 residues); below this the row is treated as misregistered
SITE_RADIUS = 12.0  # A around the reference catalytic centre, for the local refit before the 3D call
LETTER_ROLE = {"S": "nucleophile", "T": "nucleophile", "C": "nucleophile", "D": "acid", "E": "acid",
               "H": "base"}
NUC_ATOM = {"S": "OG", "T": "OG1", "C": "SG"}


def read_fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            out[name] = []
        elif name:
            out[name].append(line)
    return {k: "".join(v) for k, v in out.items()}


def entropy(chars, weights=None):
    """Shannon entropy over the 20 amino acids, gaps ignored, normalised to 0-1."""
    c = Counter()
    for i, ch in enumerate(chars):
        if ch in AA:
            c[ch] += weights[i] if weights is not None else 1
    n = sum(c.values())
    if n == 0:
        return float("nan")
    return -sum((v / n) * math.log2(v / n) for v in c.values()) / math.log2(20)


def superpose(mobile, fixed, rounds=3, cutoff=4.0):
    """Superpose on the aligned CA pairs, then refit on the pairs within the cutoff (a core fit)."""
    keep = np.ones(len(mobile), bool)
    sup = SVDSuperimposer()
    for _ in range(rounds):
        if keep.sum() < 3:
            keep[:] = True
        sup.set(fixed[keep], mobile[keep])
        sup.run()
        rot, tran = sup.get_rotran()
        moved = mobile @ rot + tran
        keep = np.linalg.norm(moved - fixed, axis=1) < cutoff
    return rot, tran


def same(a, b):
    """The HMM call carries letters, not positions, so compare as multisets."""
    return sorted(a) == sorted(b)


def geo_verdict(geo, hmm, canon, his_nuc, base_k):
    """Verdict from the structure-based triad, with the His-to-nucleophile contact as the tiebreak."""
    if not geo:
        return "not superposed"
    if geo == canon:
        return "canonical" if same(hmm, canon) else "canonical, HMM call differs"
    if base_k is not None and his_nuc and all(g == c for k, (g, c) in enumerate(zip(geo, canon)) if k != base_k):
        return "canonical, His displaced"
    if same(geo, hmm):
        return "substitution, structure and HMM agree"
    if "-" in geo:
        return "no residue at a catalytic site"
    return "substitution, structure and HMM disagree"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--component", type=int, required=True)
    a = ap.parse_args()
    D = ROOT / "data" / f"c{a.component}"
    out = D / "analysis"
    out.mkdir(exist_ok=True)

    msa = read_fasta(D / "msta" / "msta_aa.fa")
    rmap = json.load(open(D / "residue_map.json"))
    ref = json.load(open(D / "reference.json"))
    rname = ref["name"]
    col_lddt = json.load(open(D / "msta" / "msta.json"))["scores"]
    cents = {r["name"]: r for r in csv.DictReader(open(D / "centroids.tsv"), delimiter="\t")}
    names = [n for n in msa if n != rname]
    L = len(msa[rname])

    # coordinates and pLDDT per structure, in file order (matches the ungapped MSA row)
    parser = PDBParser(QUIET=True)
    ca, bf, structs = {}, {}, {}
    for n in msa:
        s = parser.get_structure(n, D / "structs" / f"{n}.pdb")
        res = [r for r in s.get_residues() if "CA" in r]
        ca[n] = np.array([r["CA"].coord for r in res])
        bf[n] = np.array([r["CA"].get_bfactor() for r in res])
        structs[n] = (s, res)
        assert len(res) == sum(ch != "-" for ch in msa[n]), n

    # column -> residue index per structure
    colidx = {}
    for n, row in msa.items():
        idx, i = [], 0
        for ch in row:
            idx.append(i if ch != "-" else -1)
            i += ch != "-"
        colidx[n] = np.array(idx)

    # superpose every centroid onto the reference with its own pairwise TM-align alignment. Fitting on
    # every MSTA pair was fragile for distant members (TM ~0.5): one bad start and the core refinement
    # converged on the wrong subset. Each MSTA row is then checked against the pairwise alignment by
    # residue pairing, which says whether the row is registered right without depending on geometry.
    pair = {}
    for line in open(D / "msta" / "ref_pairwise.m8"):
        q, t, qs, ts, qa, ta, tm, ttm = line.rstrip("\n").split("\t")
        t = t.replace(".pdb", "")
        if t == rname or t in pair:
            continue
        qi, ti, qp, tp = [], [], int(qs) - 1, int(ts) - 1
        for x, y in zip(qa, ta):
            if x != "-" and y != "-":
                qi.append(qp)
                ti.append(tp)
            qp += x != "-"
            tp += y != "-"
        pair[t] = (np.array(qi), np.array(ti), float(ttm))
    moved, rotran, consistency = {rname: ca[rname]}, {}, {}
    for n in names:
        if n not in pair or len(pair[n][0]) < 3:
            continue
        qi, ti, _ = pair[n]
        rot, tran = superpose(ca[n][ti], ca[rname][qi])
        rotran[n] = (rot, tran)
        both = (colidx[n] >= 0) & (colidx[rname] >= 0)
        pw = dict(zip(ti.tolist(), qi.tolist()))
        msta_pairs = zip(colidx[n][both].tolist(), colidx[rname][both].tolist())
        hits = [abs(pw[a] - b) <= 2 for a, b in msta_pairs if a in pw]
        consistency[n] = float(np.mean(hits)) if hits else 0.0
        if consistency[n] >= MIN_CONSISTENCY:
            moved[n] = ca[n] @ rot + tran

    # reference positions and catalytic columns
    ref_pos = [rmap[rname][i] if i >= 0 else "" for i in colidx[rname]]
    # roles from the residue letters, so a triad listed H-D-S (trypsin) or K-S-S (amidase) is read right
    letters = [c[0] for c in ref["catalytic"]]
    triad = sorted(letters, key="SDHTCE".find) if len(letters) == 3 else []
    roles = [LETTER_ROLE.get(x, "") for x in letters]
    if len(letters) != 3 or len(set(roles)) != 3 or "" in roles:
        roles = [f"site{i + 1}" for i in range(len(letters))]
    cat = {}
    for role, c in zip(roles, ref["catalytic"]):
        col = ref_pos.index(int(c[1:]))
        cat[col] = (role, c)

    weights = np.array([float(cents[n]["members"]) for n in names])
    col_rows, dev_rows = [], []
    for j in range(L):
        chars = [msa[n][j] for n in names]
        pts = {n: moved[n][colidx[n][j]] for n in moved if colidx[n][j] >= 0}
        mean = np.mean(list(pts.values()), axis=0) if pts else None
        d = {n: float(np.linalg.norm(p - mean)) for n, p in pts.items()} if len(pts) >= 3 else {}
        col_rows.append({
            "col": j + 1, "ref_pos": ref_pos[j], "ref_aa": msa[rname][j],
            "entropy": round(entropy(chars), 4),
            "entropy_weighted": round(entropy(chars, weights), 4),
            "gap_frac": round(sum(ch == "-" for ch in chars) / len(chars), 4),
            "lddt": col_lddt[j] if col_lddt[j] >= 0 else "",
            "rmsf": round(math.sqrt(np.mean([v * v for v in d.values()])), 3) if d else "",
            "n_res": len(pts),
            "catalytic": cat[j][1] + " " + cat[j][0] if j in cat else "",
        })
        for n, v in d.items():
            dev_rows.append({"name": n, "col": j + 1, "ref_pos": ref_pos[j], "aa": msa[n][j],
                             "orf_pos": rmap[n][colidx[n][j]], "ca_dev": round(v, 3),
                             "plddt": round(float(bf[n][colidx[n][j]]), 1)})

    canon = "".join(c[0] for c in ref["catalytic"])
    # catalytic columns in the reference's listed order, matching canon
    cat_cols = [ref_pos.index(int(c[1:])) for c in ref["catalytic"]]
    nuc_k = roles.index("nucleophile") if "nucleophile" in roles else None
    base_k = roles.index("base") if "base" in roles else None
    ref_cat_ca = [ca[rname][colidx[rname][j]] for j in cat_cols]
    site_centre = np.mean(ref_cat_ca, axis=0)
    call_rows = []
    for n in names:
        got = "".join(msa[n][j] for j in cat_cols)
        # geometry: the residue whose CA sits nearest each reference catalytic CA after superposition,
        # independent of how the MSTA placed the gaps
        geo, geo_d, geo_pos = "", [], []
        if n in rotran:
            rot, tran = rotran[n]
            # refit on the active-site neighbourhood: a global fit can sit 2-3 A off locally, enough for
            # "nearest CA" to pick the residue next door
            qi, ti, _ = pair[n]
            near = np.linalg.norm(ca[rname][qi] - site_centre, axis=1) < SITE_RADIUS
            if near.sum() >= 8:
                rot, tran = superpose(ca[n][ti[near]], ca[rname][qi[near]], cutoff=3.0)
            frame = ca[n] @ rot + tran
            for p in ref_cat_ca:
                dist = np.linalg.norm(frame - p, axis=1)
                i = int(np.argmin(dist))
                geo += msa[n].replace("-", "")[i] if dist[i] < 3.0 else "-"
                geo_d.append(round(float(dist[i]), 2))
                geo_pos.append(rmap[n][i])
        # a His side chain within hydrogen-bond reach of the nucleophile is the triad, wherever it sits
        his_nuc = ""
        if n in rotran and nuc_k is not None and base_k is not None and geo[nuc_k] in NUC_ATOM:
            res = structs[n][1]
            nuc = res[geo_pos[nuc_k] - rmap[n][0]]
            atom_name = NUC_ATOM[geo[nuc_k]]
            nuc_xyz = nuc[atom_name].coord if atom_name in nuc else None
            if nuc_xyz is not None:
                best = None
                for k, r in enumerate(res):
                    if r.get_resname() != "HIS":
                        continue
                    for atom in ("NE2", "ND1"):
                        if atom in r:
                            d = float(np.linalg.norm(r[atom].coord - nuc_xyz))
                            if best is None or d < best[0]:
                                best = (d, rmap[n][k])
                if best and best[0] <= 4.0:
                    his_nuc = f"H{best[1]} {best[0]:.1f}A"
        hmm = cents[n]["hmm_call"]
        # a non-canonical residue with the canonical one in the next two columns either side reads as
        # an alignment shift, not a substitution
        shifted = any(msa[n][j] != canon[k] and canon[k] in msa[n][max(0, j - 2):j + 3]
                      for k, j in enumerate(cat_cols))
        if "-" in got:
            verdict = "gap at a catalytic column"
        elif got == canon and same(hmm, canon):
            verdict = "canonical"
        elif got == canon:
            verdict = "MSTA canonical, HMM call differs"
        elif same(got, hmm):
            verdict = "substitution, MSTA and HMM agree"
        else:
            verdict = "MSTA and HMM disagree"
        call_rows.append({"name": n, "c30_id": cents[n]["c30_id"], "members": cents[n]["members"],
                          "source": cents[n]["source"], "plddt": cents[n]["plddt"],
                          "msta_triad": got, "geo_triad": geo, "geo_dist": ",".join(map(str, geo_d)),
                          "his_near_nuc": his_nuc, "hmm_call": hmm, "shift_suspected": int(shifted),
                          "tm_to_ref": round(pair[n][2], 3) if n in pair else "",
                          "msta_consistency": round(consistency.get(n, 0.0), 2),
                          "in_column_metrics": int(n in moved),
                          "verdict": verdict, "verdict_geo": geo_verdict(geo, hmm, canon, his_nuc, base_k),
                          **{f"{roles[k]}_orf_pos": (rmap[n][colidx[n][j]] if colidx[n][j] >= 0 else "")
                             for k, j in enumerate(cat_cols)}})

    for fname, rows in [("column_metrics.tsv", col_rows), ("residue_deviation.tsv", dev_rows),
                        ("catalytic_calls.tsv", call_rows)]:
        with open(out / fname, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    # metrics onto the reference structure (B-factor column), for the 3D views
    s, res = structs[rname]
    by_res = {colidx[rname][j]: r for j, r in enumerate(col_rows) if colidx[rname][j] >= 0}
    for metric in ["entropy", "rmsf", "lddt"]:
        for i, residue in enumerate(res):
            v = by_res.get(i, {}).get(metric, "")
            for atom in residue:
                atom.set_bfactor(float(v) if v not in ("", None) and not math.isnan(float(v)) else -1.0)
        io_ = PDBIO()
        io_.set_structure(s)
        io_.save(str(out / f"ref_{metric}.pdb"))

    print(f"{len(names)} centroids, {L} columns, catalytic columns "
          + ", ".join(f"{cat[j][1]}->col {j + 1}" for j in cat_cols))
    for key in ("verdict", "verdict_geo"):
        print(key)
        for v, k in Counter(r[key] for r in call_rows).most_common():
            print(f"  {k:3d}  {v}")
    print(f"  shift suspected: {sum(r['shift_suspected'] for r in call_rows)}")
    bad = [n for n in names if consistency.get(n, 0) < MIN_CONSISTENCY]
    print(f"  MSTA rows misregistered against the pairwise alignment (left out of RMSF): {len(bad)} of {len(names)}")


if __name__ == "__main__":
    main()
