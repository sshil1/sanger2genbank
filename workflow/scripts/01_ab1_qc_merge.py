#!/usr/bin/env python3
import argparse
import re
from collections import defaultdict
from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

VALID_DNA = set("ACGT")

def mott_trim(seq_str, quals, min_q=20):
    """Apply Phred/Mott trimming and strip terminal ambiguous bases."""
    if not seq_str or not quals or len(seq_str) != len(quals):
        return "", []
    limit = 10.0 ** (-min_q / 10.0)
    cur_score, best_score = 0.0, 0.0
    cur_start, best_start, best_end = 0, 0, 0
    for i, q in enumerate(quals):
        prob = 10.0 ** (-max(0, int(q)) / 10.0)
        cur_score += (limit - prob)
        if cur_score < 0.0:
            cur_score = 0.0
            cur_start = i + 1
        elif cur_score > best_score:
            best_score = cur_score
            best_start = cur_start
            best_end = i + 1
    if best_end <= best_start:
        return "", []
    s = seq_str[best_start:best_end].upper()
    q = list(quals[best_start:best_end])
    # Strip leading/trailing non-ACGT bases
    l = 0
    while l < len(s) and s[l] not in VALID_DNA:
        l += 1
    r = len(s)
    while r > l and s[r - 1] not in VALID_DNA:
        r -= 1
    return s[l:r], q[l:r]

def sanitize_id(raw_id):
    cleaned = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(raw_id).strip()).strip("_")
    return cleaned[:50]

def parse_mate_info(stem):
    """Strip optional ABI timestamp suffix and detect Forward/Reverse mate tag."""
    s = re.sub(r"_\d{8}_\d{6}$", "", stem)
    m = re.match(r"^(.+?)[_-](For|FWD|F)$", s, flags=re.I)
    if m:
        return sanitize_id(m.group(1)), "F"
    m = re.match(r"^(.+?)[_-](Rev|REV|R)$", s, flags=re.I)
    if m:
        return sanitize_id(m.group(1)), "R"
    return sanitize_id(s), "SINGLE"

def make_overlap_aligner():
    aln = PairwiseAligner()
    aln.mode = "global"
    aln.match_score = 2.0
    aln.mismatch_score = -3.0
    if hasattr(aln, "open_internal_gap_score"):
        aln.open_internal_gap_score = -5.0
        aln.extend_internal_gap_score = -1.0
        aln.end_gap_score = 0.0
    else:
        aln.open_gap_score = -5.0
        aln.extend_gap_score = -1.0
        aln.end_open_gap_score = 0.0
        aln.end_extend_gap_score = 0.0
    return aln

def merge_fr_reads(f_seq, f_q, r_seq, r_q, aligner, min_overlap=30, min_pid=85.0):
    """Merge F and reverse-complemented R reads using quality-weighted consensus."""
    r_rc = str(Seq(r_seq).reverse_complement())
    r_q_rc = list(reversed(r_q))
    aln = aligner.align(f_seq, r_rc)[0]
    fb, rb = aln.aligned
    if len(fb) == 0:
        return None

    ov_matches, ov_len = 0, 0
    for (fs, fe), (rs, re_) in zip(fb, rb):
        for k in range(int(fe - fs)):
            ov_len += 1
            if f_seq[int(fs) + k] == r_rc[int(rs) + k]:
                ov_matches += 1
    pid = ov_matches / max(1, ov_len) * 100.0
    if ov_len < min_overlap or pid < min_pid:
        return None

    cons_seq, cons_q = [], []
    f_pos, r_pos = 0, 0

    # Leading overhang from whichever read extends upstream
    f0, r0 = int(fb[0][0]), int(rb[0][0])
    if f0 > 0:
        cons_seq.extend(f_seq[:f0])
        cons_q.extend(f_q[:f0])
        f_pos = f0
    if r0 > 0:
        cons_seq.extend(r_rc[:r0])
        cons_q.extend(r_q_rc[:r0])
        r_pos = r0

    for (fs, fe), (rs, re_) in zip(fb, rb):
        fs, fe, rs, re_ = int(fs), int(fe), int(rs), int(re_)
        # Internal indel between aligned blocks
        if fs > f_pos:
            cons_seq.extend(f_seq[f_pos:fs])
            cons_q.extend(f_q[f_pos:fs])
        elif rs > r_pos:
            cons_seq.extend(r_rc[r_pos:rs])
            cons_q.extend(r_q_rc[r_pos:rs])
        for k in range(fe - fs):
            bf, br = f_seq[fs + k], r_rc[rs + k]
            qf, qr = f_q[fs + k], r_q_rc[rs + k]
            if bf == br:
                cons_seq.append(bf)
                cons_q.append(max(qf, qr))
            elif bf in VALID_DNA and br not in VALID_DNA:
                cons_seq.append(bf)
                cons_q.append(qf)
            elif br in VALID_DNA and bf not in VALID_DNA:
                cons_seq.append(br)
                cons_q.append(qr)
            elif qf >= qr:
                cons_seq.append(bf)
                cons_q.append(qf)
            else:
                cons_seq.append(br)
                cons_q.append(qr)
        f_pos, r_pos = fe, re_

    # Trailing overhang
    if f_pos < len(f_seq):
        cons_seq.extend(f_seq[f_pos:])
        cons_q.extend(f_q[f_pos:])
    if r_pos < len(r_rc):
        cons_seq.extend(r_rc[r_pos:])
        cons_q.extend(r_q_rc[r_pos:])

    return "".join(cons_seq), cons_q, ov_len, round(pid, 2)

def ambig_pct(seq_str):
    if not seq_str:
        return 100.0
    non_acgt = sum(1 for ch in seq_str if ch not in VALID_DNA)
    return round(non_acgt / len(seq_str) * 100.0, 2)

def main():
    ap = argparse.ArgumentParser(description="Trim Sanger .ab1 files, optionally merge F/R mates, and QC filter.")
    ap.add_argument("--input-dir", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-summary", required=True)
    ap.add_argument("--min-q", type=int, default=20)
    ap.add_argument("--min-len", type=int, default=200)
    ap.add_argument("--max-ambig-pct", type=float, default=2.0)
    ap.add_argument("--merge-mates", action="store_true")
    args = ap.parse_args()

    ab1_paths = sorted(Path(args.input_dir).rglob("*.ab1"))
    if not ab1_paths:
        raise SystemExit(f"ERROR: No .ab1 files found under {args.input_dir}")

    grouped = defaultdict(lambda: {"F": [], "R": [], "SINGLE": []})
    for p in ab1_paths:
        try:
            rec = SeqIO.read(p, "abi")
            quals = rec.letter_annotations.get("phred_quality", [])
            tseq, tqual = mott_trim(str(rec.seq), quals, args.min_q)
            mean_q = round(sum(tqual) / len(tqual), 2) if tqual else 0.0
            base_id, orient = parse_mate_info(p.stem)
            entry = {
                "file": str(p),
                "raw_len": len(rec.seq),
                "seq": tseq,
                "qual": tqual,
                "len": len(tseq),
                "mean_q": mean_q,
                "score": len(tseq) * mean_q,
            }
            key = base_id if args.merge_mates else sanitize_id(p.stem)
            grouped[key][orient if args.merge_mates else "SINGLE"].append(entry)
        except Exception as e:
            print(f"WARNING: failed to parse {p}: {e}")

    aligner = make_overlap_aligner()
    passed_recs, summary_rows = [], []

    for base_id in sorted(grouped):
        g = grouped[base_id]
        best_f = max(g["F"], key=lambda x: x["score"]) if g["F"] else None
        best_r = max(g["R"], key=lambda x: x["score"]) if g["R"] else None
        best_s = max(g["SINGLE"], key=lambda x: x["score"]) if g["SINGLE"] else None

        final_seq, final_q, mode, note = "", [], "SINGLE", ""
        src_files = []

        if args.merge_mates and best_f and best_r and best_f["len"] >= 50 and best_r["len"] >= 50:
            merged = merge_fr_reads(best_f["seq"], best_f["qual"], best_r["seq"], best_r["qual"], aligner)
            src_files = [Path(best_f["file"]).name, Path(best_r["file"]).name]
            if merged:
                final_seq, final_q, ov_len, ov_pid = merged
                mode = "MERGED_FR"
                note = f"overlap={ov_len}bp,pid={ov_pid}%"
            else:
                winner = best_f if best_f["score"] >= best_r["score"] else best_r
                final_seq, final_q = winner["seq"], winner["qual"]
                mode = "UNMERGED_BEST_MATE"
                note = f"kept {Path(winner['file']).name}"
        else:
            cands = [x for x in (best_f, best_r, best_s) if x is not None]
            winner = max(cands, key=lambda x: x["score"])
            final_seq, final_q = winner["seq"], winner["qual"]
            src_files = [Path(winner["file"]).name]
            mode = "SINGLE_READ"

        flen = len(final_seq)
        fmean_q = round(sum(final_q) / len(final_q), 2) if final_q else 0.0
        famb = ambig_pct(final_seq)

        if flen < args.min_len:
            status = f"FAIL_SHORT(<{args.min_len}bp)"
        elif famb > args.max_ambig_pct:
            status = f"FAIL_AMBIG(>{args.max_ambig_pct}%)"
        else:
            status = "PASS"
            passed_recs.append(SeqRecord(Seq(final_seq), id=base_id, description=""))

        summary_rows.append({
            "seq_id": base_id,
            "mode": mode,
            "clean_len": flen,
            "mean_q": fmean_q,
            "ambig_pct": famb,
            "qc_status": status,
            "source_files": ";".join(src_files),
            "note": note,
        })

    Path(args.out_fasta).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_summary).parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(passed_recs, args.out_fasta, "fasta")
    pd.DataFrame(summary_rows).to_csv(args.out_summary, sep="\t", index=False)
    print(f"QC complete: {len(passed_recs)}/{len(summary_rows)} sequences passed -> {args.out_fasta}")

if __name__ == "__main__":
    main()
