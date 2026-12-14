"""Pick a plasticome reference structure for each catalytic component, by homology.

The C0xx numbers in plasticome_reference are not the HMM component numbers, so the reference is chosen
by sequence: every 30% centroid's catalytic domain is searched (DIAMOND) against the plasticome
reference sequences, and each component takes the reference that the most of its centroids hit best,
preferring one whose catalytic letters match the component's majority HMM call.

    python scripts/00_pick_references.py            # writes references.tsv
"""
import collections
import csv
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
INP = ROOT / "data" / "inputs"
WORK = ROOT / "data" / "refpick"


def tsv(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def fasta(path):
    out, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split("|", 1)[0]
            out[name] = []
        elif name:
            out[name].append(line)
    return {k: "".join(v).upper().rstrip("*") for k, v in out.items()}


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    seqs = fasta(INP / "c30_centroids.faa")
    doms = tsv(INP / "c30_catalytic_domains.tsv")
    refs = {r["Reference PDB/AF/GenBank"]: r for r in tsv(INP / "plasticome_reference.tsv")}

    with open(WORK / "domains.faa", "w") as fh:
        for d in doms:
            s = seqs[d["orf_id"]][int(d["domain_start"]) - 1:int(d["domain_end"])]
            fh.write(f">{d['orf_id']}\n{s}\n")
    with open(WORK / "refs.faa", "w") as fh:
        for pl, r in refs.items():
            fh.write(f">{pl}\n{r['Sequence'].upper()}\n")
    subprocess.run(["diamond", "makedb", "--in", WORK / "refs.faa", "-d", WORK / "refs", "--quiet"], check=True)
    subprocess.run(["diamond", "blastp", "-q", WORK / "domains.faa", "-d", WORK / "refs", "-o", WORK / "hits.tsv",
                    "--ultra-sensitive", "-k", "1", "-e", "1e-3", "--quiet",
                    "--outfmt", "6", "qseqid", "sseqid", "pident", "bitscore"], check=True)
    best = {}
    for line in open(WORK / "hits.tsv"):
        q, s, pid, bits = line.split("\t")
        best.setdefault(q, (s, float(pid)))

    by_comp = collections.defaultdict(list)
    for d in doms:
        by_comp[int(d["component"])].append(d)

    rows = []
    for k, ds in sorted(by_comp.items(), key=lambda kv: -len(kv[1])):
        call = collections.Counter(d["catalytic_residues"].strip("{}").replace(",", "") for d in ds)
        top_call, n_top = call.most_common(1)[0]
        votes = collections.Counter(best[d["orf_id"]][0] for d in ds if d["orf_id"] in best)
        pick, why = "", "no hits"
        for pl, n in votes.most_common():
            letters = "".join(re.findall(r"[A-Z](?=\d)", refs[pl]["Catalytic Residues"]))
            if letters == top_call:
                pick, why = pl, "most hits with matching catalytic letters"
                break
            if letters.startswith(top_call):
                pick, why = pl, "most hits; reference lists extra catalytic residues"
                break
        if not pick and votes:
            pick, why = votes.most_common(1)[0][0], "most hits; catalytic letters differ, check by hand"
        pids = [best[d["orf_id"]][1] for d in ds if best.get(d["orf_id"], ("",))[0] == pick]
        rows.append({
            "component": k, "n_c30": len(ds), "hmm_majority_call": top_call,
            "hmm_majority_frac": round(n_top / len(ds), 2),
            "reference": pick, "ref_catalytic": refs[pick]["Catalytic Residues"] if pick else "",
            "ref_domain": refs[pick]["PETadex Domain Name"] if pick else "",
            "n_hit_reference": len(pids), "median_pident": round(sorted(pids)[len(pids) // 2], 1) if pids else "",
            "n_with_any_hit": sum(d["orf_id"] in best for d in ds), "why": why,
            "runner_up": ";".join(f"{pl}:{n}" for pl, n in votes.most_common(3)[1:]),
        })
    with open(ROOT / "references.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"c{r['component']:<3} n={r['n_c30']:<5} {r['hmm_majority_call']:<5} -> {r['reference']:<6} "
              f"{r['ref_catalytic']:<16} hit {r['n_hit_reference']}/{r['n_c30']} pid {r['median_pident']}  {r['why']}")


if __name__ == "__main__":
    main()
