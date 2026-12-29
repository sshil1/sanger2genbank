#!/usr/bin/env python3
import argparse
from collections import defaultdict
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def clean_val(v):
    s = "" if pd.isna(v) else str(v).strip()
    return s.replace("[", "(").replace("]", ")")

def assign_track_and_batch(seq_id, organism, title):
    ol = f"{organism}".lower()
    tl = f"{seq_id} {title}".lower()

    # Track A: NCBI Submission Portal Wizards (auto-annotated)
    if "influenza a virus" in ol or "influenza a" in tl:
        return "TrackA_Portal_Wizard", "04_Viral_Influenza_A_H5"
    if ("16s ribosomal rna" in tl or "16s rrna" in tl or "_16s_" in tl) and "mycoplasma" not in ol:
        return "TrackA_Portal_Wizard", "07a_Bacterial_16S_rRNA"

    # Track B: table2asn .sqn batches
    if ("bos " in ol or "bubalus" in ol) and ("hsp70" in tl or "hspa1a" in tl or "heat shock" in tl):
        return "TrackB_table2asn_SQN", "01_Bovine_HSP70_5UTR_PartialCDS_with_TBL"
    if "bos " in ol and any(k in tl for k in ("cd18", "itgb2", "fanci", "smc2", "blad", "cvm", "hh1", "hh3", "hh4", "umps")):
        return "TrackB_table2asn_SQN", "02_Bovine_Congenital_and_Genomic_Markers"
    if any(k in tl for k in ("d-loop", "dloop", "control region", "hyvr", "mitochondri")):
        return "TrackB_table2asn_SQN", "03a_Combined_mtDNA_Dloop"
    if "capra hircus" in ol or "ovis aries" in ol:
        return "TrackB_table2asn_SQN", "03b_Goat_Nuclear_Genes_BMP15_Markers"
    if any(k in ol for k in ("aviadenovirus", "fowl adenovirus", "infectious bursal disease", "avian paramyxovirus", "chicken anemia virus")):
        return "TrackB_table2asn_SQN", "05_Viral_Avian_IBDV_FAdV_APMV_CAV"
    if "morbillivirus" in ol or "pprv" in tl:
        return "TrackB_table2asn_SQN", "06a_Viral_PPRV_Morbillivirus"
    if "hepatitis e virus" in ol or "virus" in ol:
        return "TrackB_table2asn_SQN", "06b_Viral_Hepatitis_E_HEV"
    if any(k in ol for k in ("babesia", "theileria", "cytauxzoon", "trypanosoma", "anaplasma", "mycoplasma")):
        return "TrackB_table2asn_SQN", "08_Protozoa_and_Hemoplasma"
    if "gallus gallus" in ol or "coturnix" in ol or "excalfactoria" in ol:
        return "TrackB_table2asn_SQN", "09b_Avian_Host_Nuclear_Genes"
    if any(k in ol for k in ("salmonella", "escherichia", "klebsiella", "enterobacter", "proteus", "avibacterium", "brachyspira", "staphylococcus", "streptococcus", "pasteurella")):
        return "TrackB_table2asn_SQN", "07b_Bacterial_Genomic_and_AMR_Loci"
    return "TrackB_table2asn_SQN", "10_Other_Genomic_Loci"

def tracka_defline(row):
    mods = []
    for col, tag in [
        ("Organism", "organism"), ("Isolate", "isolate"), ("Host", "host"),
        ("geo_loc_name", "geo_loc_name"), ("Collection_date", "collection-date"),
        ("Isolation_source", "isolation-source"), ("Note", "note")
    ]:
        val = clean_val(row.get(col, ""))
        if val:
            mods.append(f"[{tag}={val}]")
    return " ".join(mods)

def main():
    ap = argparse.ArgumentParser(description="Route BLAST-verified sequences into Track A (Portal .fsa) and Track B (table2asn .sqn) batches.")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--tax-tsv", required=True)
    ap.add_argument("--meta-tsv", required=True)
    ap.add_argument("--track-a-dir", required=True)
    ap.add_argument("--track-b-dir", required=True)
    ap.add_argument("--out-manifest", required=True)
    ap.add_argument("--rename-tsv", default="")
    ap.add_argument("--exclude-tsv", default="")
    args = ap.parse_args()

    rename_map = {}
    if args.rename_tsv and Path(args.rename_tsv).exists():
        rdf = pd.read_csv(args.rename_tsv, sep="\t", dtype=str).fillna("")
        rename_map = dict(zip(rdf.iloc[:, 0], rdf.iloc[:, 1]))

    exclude_map = {}
    if args.exclude_tsv and Path(args.exclude_tsv).exists():
        edf = pd.read_csv(args.exclude_tsv, sep="\t", dtype=str).fillna("")
        exclude_map = dict(zip(edf.iloc[:, 0], edf.iloc[:, 1] if edf.shape[1] > 1 else ["excluded"] * len(edf)))

    seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.fasta, "fasta")}
    tax_df = pd.read_csv(args.tax_tsv, sep="\t", dtype=str).fillna("")
    tax_map = {r["seq_id"]: r.to_dict() for _, r in tax_df.iterrows()}

    meta_map = {}
    if Path(args.meta_tsv).exists():
        mdf = pd.read_csv(args.meta_tsv, sep="\t", dtype=str).fillna("")
        mdf.columns = [c.strip().lower() for c in mdf.columns]
        key_col = next((c for c in ("seq_id", "sequence_id", "isolate", "sample_id") if c in mdf.columns), mdf.columns[0])
        for _, r in mdf.iterrows():
            meta_map[str(r[key_col]).strip()] = r.to_dict()

    ta_root = Path(args.track_a_dir)
    tb_root = Path(args.track_b_dir)
    ta_root.mkdir(parents=True, exist_ok=True)
    tb_root.mkdir(parents=True, exist_ok=True)

    buckets = defaultdict(list)
    manifest_rows = []

    for orig_id, seq_str in seqs.items():
        sid = rename_map.get(orig_id, orig_id)
        if orig_id in exclude_map or sid in exclude_map:
            reason = exclude_map.get(orig_id, exclude_map.get(sid, "excluded"))
            manifest_rows.append({"seq_id": sid, "track": "EXCLUDED", "batch": "", "organism": "", "reason": reason})
            continue

        t = tax_map.get(orig_id, {})
        m = meta_map.get(sid, meta_map.get(orig_id, {}))
        org = clean_val(m.get("organism", "")) or clean_val(t.get("organism", ""))
        title = clean_val(t.get("remote_title", ""))

        if t.get("blast_status", "") == "NO_HIT" and not org:
            manifest_rows.append({"seq_id": sid, "track": "EXCLUDED", "batch": "", "organism": "", "reason": "BLAST_NO_HIT"})
            continue

        track, batch = assign_track_and_batch(sid, org, title)
        row = {
            "Sequence_ID": sid,
            "Organism": org,
            "Isolate": clean_val(m.get("isolate", "")) or sid,
            "Host": clean_val(m.get("host", "")),
            "geo_loc_name": clean_val(m.get("geo_loc_name", "")),
            "Collection_date": clean_val(m.get("collection_date", "")),
            "Isolation_source": clean_val(m.get("isolation_source", "")),
            "Note": clean_val(m.get("note", "")),
        }
        buckets[(track, batch)].append((sid, seq_str, row))
        manifest_rows.append({"seq_id": sid, "track": track, "batch": batch, "organism": org, "reason": "ROUTED"})

    for (track, batch), items in sorted(buckets.items()):
        bdir = (ta_root if track == "TrackA_Portal_Wizard" else tb_root) / batch
        bdir.mkdir(parents=True, exist_ok=True)
        recs = [
            SeqRecord(Seq(s), id=sid, description=(tracka_defline(r) if track == "TrackA_Portal_Wizard" else ""))
            for sid, s, r in items
        ]
        SeqIO.write(recs, bdir / f"{batch}.fsa", "fasta")
        pd.DataFrame([r for _, _, r in items]).to_csv(bdir / f"{batch}_source_modifiers.tsv", sep="\t", index=False)

    Path(args.out_manifest).parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(manifest_rows).to_csv(args.out_manifest, sep="\t", index=False)
    print(f"Routed {sum(len(v) for v in buckets.values())} sequences across {len(buckets)} batches.")

if __name__ == "__main__":
    main()
