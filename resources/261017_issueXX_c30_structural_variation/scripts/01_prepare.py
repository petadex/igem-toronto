"""Select the 30% centroids of one catalytic component, fetch their structures and trim them to the
catalytic domain.

    python scripts/01_prepare.py --component 2 --ref PL79

Writes data/c<K>/centroids.tsv (one row per centroid, kept or not and why), data/c<K>/structs/*.pdb
(domain-trimmed, plus the full reference as REF_<PL>.pdb) and data/c<K>/residue_map.json (for every
structure written, the ORF position of each residue in file order).
"""
import argparse
import csv
import gzip
import io
import json
import subprocess
import urllib.request
from pathlib import Path

from Bio.PDB import MMCIFParser, PDBIO, Select
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parent.parent
INP = ROOT / "data" / "inputs"
PUBLIC = "https://petadex-protein-structures.s3.amazonaws.com/"
PL_S3 = "s3://petadex/petadex.v260701/1_pazy_cleaning/plasticome_structures/{}.cif"


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split("|", 1)[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper().rstrip("*") for k, v in seqs.items()}


def fetch(key, cache):
    """Return mmCIF text for an s3:// key in the public structures bucket, cached on disk."""
    local = cache / key.rsplit("/", 1)[-1]
    if not local.exists():
        url = PUBLIC + key.split("petadex-protein-structures/", 1)[1]
        local.write_bytes(urllib.request.urlopen(url, timeout=60).read())
    raw = local.read_bytes()
    return gzip.decompress(raw).decode() if local.suffix == ".gz" else raw.decode()


def first_chain(cif_text, name):
    s = MMCIFParser(QUIET=True).get_structure(name, io.StringIO(cif_text))
    chain = next(s[0].get_chains())
    residues = [r for r in chain if r.id[0] == " " and "CA" in r]
    return s, chain, residues


class Keep(Select):
    def __init__(self, chain_id, keep_ids):
        self.chain_id, self.keep_ids = chain_id, keep_ids

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        return residue.id in self.keep_ids


def plddt(residues):
    b = [r["CA"].get_bfactor() for r in residues]
    m = sum(b) / len(b)
    return m * 100 if max(b) <= 1.0 else m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--component", type=int, required=True)
    ap.add_argument("--ref", required=True, help="plasticome reference structure, e.g. PL79")
    ap.add_argument("--min-plddt", type=float, default=70.0, help="minimum mean pLDDT over the domain")
    ap.add_argument("--pad", type=int, default=0, help="residues kept either side of the HMM domain")
    a = ap.parse_args()

    out = ROOT / "data" / f"c{a.component}"
    structs, cache = out / "structs", ROOT / "data" / "cache"
    structs.mkdir(parents=True, exist_ok=True)
    cache.mkdir(parents=True, exist_ok=True)

    index = {r["orf_id"]: r for r in read_tsv(INP / "c30_structure_index.tsv")}
    domains = [r for r in read_tsv(INP / "c30_catalytic_domains.tsv") if int(r["component"]) == a.component]
    seqs = read_fasta(INP / "c30_centroids.faa")
    ref_row = next(r for r in read_tsv(INP / "plasticome_reference.tsv") if r["Reference PDB/AF/GenBank"] == a.ref)
    ref_cat = ref_row["Catalytic Residues"].split(",")

    residue_map, rows = {}, []

    # reference: kept full length, catalytic letters checked against the curated positions
    ref_cif = cache / f"{a.ref}.cif"
    if not ref_cif.exists():
        subprocess.run(["aws", "s3", "cp", PL_S3.format(a.ref), str(ref_cif), "--quiet"], check=True)
    s, chain, res = first_chain(ref_cif.read_text(), a.ref)
    struct_seq = "".join(seq1(r.get_resname()) for r in res)
    off = ref_row["Sequence"].upper().find(struct_seq)
    if off < 0:
        raise SystemExit(f"{a.ref}: structure sequence is not a substring of the reference sequence")
    positions = [off + i + 1 for i in range(len(res))]
    for c in ref_cat:
        p = int(c[1:])
        got = struct_seq[positions.index(p)] if p in positions else "-"
        if got != c[0]:
            raise SystemExit(f"{a.ref}: catalytic {c} but structure has {got} at {p}")
    ref_name = f"REF_{a.ref}"
    io_ = PDBIO()
    io_.set_structure(s)
    io_.save(str(structs / f"{ref_name}.pdb"), Keep(chain.id, {r.id for r in res}))
    residue_map[ref_name] = positions
    json.dump({"name": ref_name, "pl": a.ref, "catalytic": ref_cat, "domain": ref_row["PETadex Domain Name"]},
              open(out / "reference.json", "w"), indent=1)

    for d in domains:
        idx = index[d["orf_id"]]
        name = f"c30_{idx['c30_id']}"
        row = {"name": name, "orf_id": d["orf_id"], "c30_id": idx["c30_id"], "members": idx["member_count"],
               "source": idx["centroid_source"], "structure_source": idx["structure_source"],
               "hmm_call": d["catalytic_residues"].strip("{}").replace(",", ""),
               "dom_start": d["domain_start"], "dom_end": d["domain_end"], "dom_len": "", "plddt": "",
               "kept": 0, "reason": ""}
        rows.append(row)
        seq = seqs.get(d["orf_id"])
        if seq is None:
            row["reason"] = "no_sequence"
            continue
        ds = max(1, int(d["domain_start"]) - a.pad)
        de = min(len(seq), int(d["domain_end"]) + a.pad)
        dom = seq[ds - 1:de]
        try:
            s, chain, res = first_chain(fetch(idx["structure_key"], cache), name)
        except Exception as e:  # noqa: BLE001  a failed download is recorded, not fatal
            row["reason"] = f"fetch_failed:{type(e).__name__}"
            continue
        struct_seq = "".join(seq1(r.get_resname()) for r in res)
        hit = struct_seq.find(dom)
        if hit < 0:
            row["reason"] = "domain_not_in_structure"
            continue
        dres = res[hit:hit + len(dom)]
        row["dom_len"] = len(dres)
        row["plddt"] = round(plddt(dres), 1)
        if row["plddt"] < a.min_plddt:
            row["reason"] = "low_plddt"
            continue
        io_ = PDBIO()
        io_.set_structure(s)
        io_.save(str(structs / f"{name}.pdb"), Keep(chain.id, {r.id for r in dres}))
        residue_map[name] = list(range(ds, ds + len(dres)))
        row["kept"] = 1

    with open(out / "centroids.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    json.dump(residue_map, open(out / "residue_map.json", "w"))
    kept = sum(r["kept"] for r in rows)
    print(f"component {a.component}: {len(rows)} centroids, {kept} kept, reference {a.ref} {ref_cat}")
    for reason in sorted({r["reason"] for r in rows if r["reason"]}):
        print(f"  dropped {reason}: {sum(r['reason'] == reason for r in rows)}")


if __name__ == "__main__":
    main()
