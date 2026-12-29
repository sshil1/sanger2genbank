#!/usr/bin/env python3
import argparse
import subprocess
import tempfile
import time
from pathlib import Path
import pandas as pd
from Bio import Entrez, SeqIO

OUTFMT = "6 qseqid saccver pident length qlen qcovs evalue bitscore sscinames stitle"
COLS = ["seq_id", "remote_acc", "pident", "alen", "qlen", "qcov", "evalue", "bitscore", "organism", "remote_title"]

def run_blast_chunk(records, mode, db, evalue, threads):
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as tf:
        qpath = Path(tf.name)
    SeqIO.write(records, qpath, "fasta")
    cmd = [
        "blastn", "-query", str(qpath), "-db", db,
        "-evalue", str(evalue), "-max_target_seqs", "5", "-max_hsps", "1",
        "-outfmt", OUTFMT
    ]
    if mode == "remote":
        cmd.append("-remote")
    else:
        cmd.extend(["-num_threads", str(threads)])

    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if res.returncode != 0:
            raise RuntimeError(res.stderr.strip()[:300])
        hits = {}
        for ln in res.stdout.splitlines():
            parts = ln.split("\t")
            if len(parts) < 10:
                continue
            qid = parts[0]
            # Keep top hit by bitscore
            if qid not in hits:
                hits[qid] = {
                    "seq_id": qid,
                    "remote_acc": parts[1],
                    "pident": float(parts[2]),
                    "alen": int(parts[3]),
                    "qlen": int(parts[4]),
                    "qcov": float(parts[5]),
                    "evalue": float(parts[6]),
                    "bitscore": float(parts[7]),
                    "organism": parts[8].split(";")[0].strip(),
                    "remote_title": parts[9].strip(),
                }
        return hits
    finally:
        qpath.unlink(missing_ok=True)

def enrich_organism_entrez(acc, cache):
    if not acc:
        return ""
    if acc in cache:
        return cache[acc]
    try:
        h = Entrez.esummary(db="nucleotide", id=acc)
        summ = Entrez.read(h)
        h.close()
        time.sleep(0.35)
        org = str(summ[0].get("Organism", "")).strip() if summ else ""
        cache[acc] = org
        return org
    except Exception:
        cache[acc] = ""
        return ""

def main():
    ap = argparse.ArgumentParser(description="Resumable BLASTn taxonomy and reference verification.")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--mode", choices=["remote", "local"], default="remote")
    ap.add_argument("--db", default="nt")
    ap.add_argument("--evalue", type=float, default=1e-20)
    ap.add_argument("--min-pident", type=float, default=85.0)
    ap.add_argument("--email", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--chunk-size", type=int, default=15)
    args = ap.parse_args()

    Entrez.email = args.email
    out_p = Path(args.out_tsv)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    ckpt_p = out_p.with_suffix(".partial.tsv")

    all_recs = list(SeqIO.parse(args.fasta, "fasta"))
    done_map = {}
    if ckpt_p.exists():
        prev = pd.read_csv(ckpt_p, sep="\t", dtype=str).fillna("")
        for _, r in prev.iterrows():
            done_map[r["seq_id"]] = r.to_dict()
        print(f"Resuming BLAST from checkpoint: {len(done_map)}/{len(all_recs)} already completed.")

    pending = [r for r in all_recs if r.id not in done_map]
    csize = args.chunk_size if args.mode == "remote" else max(50, len(pending))
    org_cache = {}

    for i in range(0, len(pending), csize):
        chunk = pending[i:i + csize]
        hits = {}
        for attempt in range(1, 4):
            try:
                hits = run_blast_chunk(chunk, args.mode, args.db, args.evalue, args.threads)
                break
            except Exception as e:
                print(f"WARNING: BLAST chunk {i // csize + 1} attempt {attempt} failed: {e}")
                time.sleep(5 * attempt)

        for r in chunk:
            h = hits.get(r.id)
            if h:
                org = h["organism"]
                if not org or org.upper() == "N/A":
                    org = enrich_organism_entrez(h["remote_acc"], org_cache)
                status = "PASS" if h["pident"] >= args.min_pident else f"LOW_PID(<{args.min_pident}%)"
                row = {**h, "organism": org, "blast_status": status}
            else:
                row = {
                    "seq_id": r.id, "remote_acc": "", "pident": 0.0, "alen": 0,
                    "qlen": len(r.seq), "qcov": 0.0, "evalue": 1.0, "bitscore": 0.0,
                    "organism": "", "remote_title": "", "blast_status": "NO_HIT",
                }
            done_map[r.id] = row

        # Save resumable checkpoint after every chunk
        pd.DataFrame([done_map[r.id] for r in all_recs if r.id in done_map]).to_csv(ckpt_p, sep="\t", index=False)
        if args.mode == "remote" and i + csize < len(pending):
            time.sleep(2)

    final_df = pd.DataFrame([done_map[r.id] for r in all_recs])
    final_df.to_csv(out_p, sep="\t", index=False)
    ckpt_p.unlink(missing_ok=True)
    n_pass = int((final_df["blast_status"] == "PASS").sum()) if not final_df.empty else 0
    print(f"BLAST verification complete: {n_pass}/{len(final_df)} passed (>={args.min_pident}% id) -> {out_p}")

if __name__ == "__main__":
    main()
