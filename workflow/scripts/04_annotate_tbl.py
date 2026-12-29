#!/usr/bin/env python3
import argparse
import re
import time
from pathlib import Path
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

RNA_VIRUS_KEYWORDS = (
    "infectious bursal disease virus",
    "avian paramyxovirus",
    "morbillivirus caprinae",
    "hepatitis e virus",
    "influenza a virus",
)

BACT_PROT_QUERIES = {
    "gyra": ('gyrA[Gene] AND "Salmonella enterica"[Organism] AND 800:950[SLEN]', "gyrA", "DNA gyrase subunit A"),
    "inva": ('invA[Gene] AND "Salmonella enterica"[Organism] AND 600:750[SLEN]', "invA", "invasion protein InvA"),
    "sul1": ('sul1[Gene] AND "Salmonella enterica"[Organism] AND 250:320[SLEN]', "sul1", "sulfonamide-resistant dihydropteroate synthase Sul1"),
    "qnrs": ('qnrS[Gene] AND "Klebsiella pneumoniae"[Organism] AND 200:250[SLEN]', "qnrS", "quinolone resistance pentapeptide repeat protein QnrS"),
}

def make_aa_aligner():
    aln = PairwiseAligner()
    aln.mode = "local"
    aln.match_score = 3.0
    aln.mismatch_score = -1.0
    aln.open_gap_score = -5.0
    aln.extend_gap_score = -1.0
    return aln

def clean_val(v):
    s = "" if pd.isna(v) else str(v).strip()
    return s.replace("[", "(").replace("]", ")")

def infer_gcode_and_moltype(batch_name, org, sid):
    bl = batch_name.lower()
    ol = str(org or "").lower()
    if "mtdna" in bl or "dloop" in bl:
        return "[location=mitochondrion] [mgcode=2]"
    if "mycoplasma" in ol:
        return "[gcode=4]"
    if "bacterial" in bl or "amr" in bl:
        return "[gcode=11]"
    if any(v in ol for v in RNA_VIRUS_KEYWORDS):
        return "[moltype=genomic RNA] [gcode=1]"
    if "cdna" in str(sid).lower():
        return "[moltype=mRNA] [gcode=1]"
    return "[gcode=1]"

def build_defline(row, batch_name):
    mods = []
    for col, tag in [
        ("Organism", "organism"),
        ("Isolate", "isolate"),
        ("Host", "host"),
        ("geo_loc_name", "geo_loc_name"),
        ("Collection_date", "collection-date"),
        ("Isolation_source", "isolation-source"),
    ]:
        val = clean_val(row.get(col, ""))
        if val:
            mods.append(f"[{tag}={val}]")
    mods.append(infer_gcode_and_moltype(batch_name, row.get("Organism", ""), row.get("Sequence_ID", "")))
    note = clean_val(row.get("Note", ""))
    if note:
        mods.append(f"[note={note}]")
    return " ".join(mods)

def fetch_nucl_proteins(acc, cache):
    if not acc or acc.startswith(("CP", "AP", "LR", "OZ", "NC_000", "NZ_")):
        return []
    if acc in cache:
        return cache[acc]
    prots = []
    try:
        h = Entrez.efetch(db="nucleotide", id=acc, rettype="gb", retmode="text")
        gb = SeqIO.read(h, "genbank")
        h.close()
        time.sleep(0.35)
        for f in gb.features:
            if f.type == "CDS" and "translation" in f.qualifiers:
                pseq = str(f.qualifiers["translation"][0]).upper().strip("*")
                if len(pseq) >= 20:
                    gname = (f.qualifiers.get("gene", [""])[0] or "").strip()
                    pname = (f.qualifiers.get("product", [""])[0] or "").strip()
                    prots.append((pseq, gname, pname))
    except Exception as e:
        print(f"WARNING: Entrez fetch failed for {acc}: {e}")
    cache[acc] = prots
    return prots

def fetch_bact_protein(key, cache):
    if key in cache:
        return cache[key]
    term, gname, pname = BACT_PROT_QUERIES[key]
    prots = []
    try:
        sh = Entrez.esearch(db="protein", term=term, retmax=5)
        ids = Entrez.read(sh)["IdList"]
        sh.close()
        time.sleep(0.35)
        if ids:
            fh = Entrez.efetch(db="protein", id=ids[0], rettype="fasta", retmode="text")
            rec = SeqIO.read(fh, "fasta")
            fh.close()
            time.sleep(0.35)
            prots = [(str(rec.seq).upper().strip("*"), gname, pname)]
    except Exception as e:
        print(f"WARNING: protein lookup failed for {key}: {e}")
    cache[key] = prots
    return prots

def align_aa(ref_aa, q_aa, aa_aln):
    if len(q_aa) < 15 or len(ref_aa) < 15:
        return 0.0, 0.0, 0.0
    aln = aa_aln.align(ref_aa, q_aa)[0]
    tb, qb = aln.aligned
    if len(tb) == 0:
        return 0.0, 0.0, 0.0
    matches, alen = 0, 0
    for (ts, te), (qs, qe) in zip(tb, qb):
        for k in range(int(te - ts)):
            alen += 1
            if ref_aa[int(ts) + k] == q_aa[int(qs) + k]:
                matches += 1
    return aln.score, round(matches / max(1, alen) * 100.0, 1), round(alen / max(1, len(q_aa)) * 100.0, 1)

def protein_guided_cds(q_str, ref_prots, table, aa_aln, fb_gene="", fb_prod="", max_trim_bp=45):
    if not ref_prots:
        return q_str, None, "NO_REF_PROT"
    rc_str = str(Seq(q_str).reverse_complement())
    best = None
    for orient, s_use in (("FWD", q_str), ("REVCOMP", rc_str)):
        for f0 in (0, 1, 2):
            sub = s_use[f0:]
            tlen = (len(sub) // 3) * 3
            if tlen < 45:
                continue
            aa = str(Seq(sub[:tlen]).translate(table=table))
            aa_safe = aa.replace("*", "X")
            for pseq, gname, pname in ref_prots:
                score, pid, qcov = align_aa(pseq, aa_safe, aa_aln)
                n_int = aa[:-1].count("*")
                rank = (score - n_int * 35.0, pid)
                if best is None or rank > best[0]:
                    best = (rank, orient, s_use, f0, aa, pseq, gname, pname, pid, qcov, n_int)

    if best is None:
        return q_str, None, "NO_AA_MATCH"

    _, orient, s_use, f0, aa, pseq, gname, pname, pid, qcov, n_int = best
    if pid < 70.0 or qcov < 50.0:
        return s_use, None, f"LOW_AA_MATCH(pid={pid}%,cov={qcov}%)"

    gene_out = (gname or fb_gene).strip()
    prod_out = (pname or fb_prod).strip() or "hypothetical protein"
    L = len(s_use)

    if n_int == 0:
        e_str = str(f0 + len(aa) * 3) if aa.endswith("*") else f">{L}"
        return s_use, ("<1", e_str, f0 + 1, gene_out, prod_out, orient, pid, "0_stops"), "CDS_OK"

    stops = [(f0 + i * 3 + 1, f0 + i * 3 + 3, i + 1) for i in range(len(aa) - 1) if aa[i] == "*"]
    lcut, rcut, can_trim = 0, L, True
    for ns, ne, _ in stops:
        if ne <= max_trim_bp:
            lcut = max(lcut, ne)
        elif ns >= L - max_trim_bp + 1:
            rcut = min(rcut, ns - 1)
        else:
            can_trim = False
            break

    if can_trim and (rcut - lcut) >= 200:
        trimmed = s_use[lcut:rcut]
        nf0 = (f0 - lcut) % 3
        sub2 = trimmed[nf0:]
        tlen2 = (len(sub2) // 3) * 3
        aa2 = str(Seq(sub2[:tlen2]).translate(table=table)) if tlen2 >= 45 else "*"
        if aa2[:-1].count("*") == 0 and not trimmed.startswith("N") and not trimmed.endswith("N"):
            _, pid2, _ = align_aa(pseq, aa2.replace("*", "X"), aa_aln)
            e_str = str(nf0 + len(aa2) * 3) if aa2.endswith("*") else f">{len(trimmed)}"
            return trimmed, ("<1", e_str, nf0 + 1, gene_out, prod_out, orient, pid2, f"trim_5p-{lcut}_3p-{L-rcut}"), "CDS_OK"

    sdesc = ",".join(f"nt{ns}-{ne}(AA{ap})" for ns, ne, ap in stops[:3])
    return s_use, None, f"MID_SEQ_STOP({sdesc},aa_id={pid}%)"

def fmt_cds(sid, s_str, e_str, cs, gname, pname):
    lines = [f">Feature {sid}"]
    if gname:
        lines.extend([f"{s_str}\t{e_str}\tgene", f"\t\t\tgene\t{gname}"])
    lines.extend([f"{s_str}\t{e_str}\tCDS", f"\t\t\tproduct\t{pname}", f"\t\t\tcodon_start\t{cs}"])
    return "\n".join(lines) + "\n"

def fmt_hsp70_5utr_cds(sid, q_seq):
    """Annotate bovine HSPA1A 5' UTR + partial CDS if conserved ATG start motif is present."""
    L = len(q_seq)
    m = re.search(r"ATGGCGAA|ATGGCAAA|ATGGCCAA", q_seq[max(0, L - 140):])
    if m:
        start_1b = max(0, L - 140) + m.start() + 1
        sub = q_seq[start_1b - 1:]
        tlen = (len(sub) // 3) * 3
        if tlen >= 9 and "*" not in str(Seq(sub[:tlen]).translate(table=1)):
            return (
                f">Feature {sid}\n"
                f"<1\t>{L}\tgene\n\t\t\tgene\tHSPA1A\n"
                f"{start_1b}\t>{L}\tCDS\n\t\t\tproduct\theat shock 70 kDa protein 1A\n\t\t\tcodon_start\t1\n"
            ), f"CDS(HSPA1A,{start_1b}..>{L})"
    return (
        f">Feature {sid}\n"
        f"<1\t>{L}\tgene\n\t\t\tgene\tHSPA1A\n"
        f"<1\t>{L}\tmisc_feature\n\t\t\tnote\tHSPA1A 5' UTR partial sequence\n"
    ), "5UTR(HSPA1A)"

def fmt_misc(sid, L, gname, note_txt):
    lines = [f">Feature {sid}"]
    if gname:
        lines.extend([f"<1\t>{L}\tgene", f"\t\t\tgene\t{gname}"])
    lines.extend([f"<1\t>{L}\tmisc_feature", f"\t\t\tnote\t{note_txt}"])
    return "\n".join(lines) + "\n"

def fmt_rrna(sid, L, prod):
    return f">Feature {sid}\n<1\t>{L}\trRNA\n\t\t\tproduct\t{prod}\n"

def fmt_dloop(sid, L):
    return f">Feature {sid}\n<1\t>{L}\tD-loop\n"

def main():
    ap = argparse.ArgumentParser(description="Generate NCBI 5-column .tbl annotations and oriented .fsa for a Track B batch.")
    ap.add_argument("--batch-name", required=True)
    ap.add_argument("--in-fsa", required=True)
    ap.add_argument("--in-tsv", required=True)
    ap.add_argument("--tax-tsv", required=True)
    ap.add_argument("--out-fsa", required=True)
    ap.add_argument("--out-tbl", required=True)
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-log", required=True)
    ap.add_argument("--email", required=True)
    ap.add_argument("--max-trim-bp", type=int, default=45)
    args = ap.parse_args()

    Entrez.email = args.email
    bname = args.batch_name
    bl = bname.lower()

    seq_dict = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.in_fsa, "fasta")}
    tsv_df = pd.read_csv(args.in_tsv, sep="\t", dtype=str).fillna("")
    tax_df = pd.read_csv(args.tax_tsv, sep="\t", dtype=str).fillna("")
    id_col = "seq_id" if "seq_id" in tax_df.columns else tax_df.columns[0]
    tax_map = {str(r[id_col]): r.to_dict() for _, r in tax_df.iterrows()}

    aa_aln = make_aa_aligner()
    nucl_cache, bact_cache = {}, {}
    new_recs, tbl_blocks, log_rows = [], [], []

    for _, row in tsv_df.iterrows():
        sid = row["Sequence_ID"]
        if sid not in seq_dict:
            continue
        q_seq = seq_dict[sid]
        L = len(q_seq)
        org = row.get("Organism", "")
        tm = tax_map.get(sid, {})
        racc = str(tm.get("remote_acc", tm.get("saccver", "")) or "")
        rtitle = str(tm.get("remote_title", tm.get("stitle", "")) or "")
        q_final, block, tag = q_seq, "", ""

        if "hsp70" in bl:
            block, tag = fmt_hsp70_5utr_cds(sid, q_seq)
        elif "mtdna" in bl or "dloop" in bl:
            block, tag = fmt_dloop(sid, L), "D-loop"
        elif "protozoa" in bl or "hemoplasma" in bl or "rrna" in bl:
            prod = "16S ribosomal RNA" if "mycoplasma" in org.lower() else "18S ribosomal RNA"
            block, tag = fmt_rrna(sid, L, prod), f"rRNA({prod[:3]})"
        elif "congenital" in bl or "genomic_markers" in bl:
            tl = f"{sid} {rtitle}".lower()
            if "fanci" in tl:
                block, tag = fmt_misc(sid, L, "FANCI", "FANCI genomic marker region"), "GENE+MISC(FANCI)"
            elif "smc2" in tl or "hh3" in tl:
                block, tag = fmt_misc(sid, L, "SMC2", "SMC2 genomic marker region"), "GENE+MISC(SMC2)"
            else:
                block, tag = fmt_misc(sid, L, "ITGB2", "ITGB2 (CD18) genomic marker region"), "GENE+MISC(ITGB2)"
        elif "bacterial" in bl or "amr" in bl:
            sl = sid.lower()
            bkey = next((k for k in BACT_PROT_QUERIES if k in sl), None)
            if bkey:
                gname, pname = BACT_PROT_QUERIES[bkey][1], BACT_PROT_QUERIES[bkey][2]
                prots = fetch_bact_protein(bkey, bact_cache)
                q_ori, hit, st = protein_guided_cds(q_seq, prots, 11, aa_aln, gname, pname, args.max_trim_bp)
                if hit:
                    q_final = q_ori
                    s_s, e_s, cs, gn, pn, ori, pid, tnote = hit
                    block, tag = fmt_cds(sid, s_s, e_s, cs, gname, pname), f"CDS({gname},cs={cs},aa={pid}%,{tnote})"
                else:
                    block, tag = fmt_misc(sid, L, gname, f"{pname} partial genomic region"), f"FALLBACK_MISC({gname},{st})"
            else:
                block, tag = fmt_misc(sid, L, "", f"partial bacterial genomic region (ref {racc})"), "MISC(bacterial_locus)"
        else:
            prots = fetch_nucl_proteins(racc, nucl_cache) if racc else []
            q_ori, hit, st = protein_guided_cds(q_seq, prots, 1, aa_aln, "", "", args.max_trim_bp)
            if hit:
                q_final = q_ori
                s_s, e_s, cs, gn, pn, ori, pid, tnote = hit
                block, tag = fmt_cds(sid, s_s, e_s, cs, gn, pn), f"CDS({gn or pn[:18]},cs={cs},aa={pid}%,{tnote})"
            else:
                block, tag = fmt_misc(sid, L, "", f"partial genomic sequence (closest ref {racc})"), f"FALLBACK_MISC({st})"

        new_recs.append(SeqRecord(Seq(q_final), id=sid, description=build_defline(row, bname)))
        tbl_blocks.append(block)
        log_rows.append({"batch": bname, "seq_id": sid, "organism": org, "len": len(q_final), "annotation": tag})

    for p in (args.out_fsa, args.out_tbl, args.out_tsv, args.out_log):
        Path(p).parent.mkdir(parents=True, exist_ok=True)

    SeqIO.write(new_recs, args.out_fsa, "fasta")
    Path(args.out_tbl).write_text("".join(tbl_blocks))
    tsv_df.to_csv(args.out_tsv, sep="\t", index=False)
    pd.DataFrame(log_rows).to_csv(args.out_log, sep="\t", index=False)
    print(f"Annotated {bname}: {len(new_recs)} sequences written to {args.out_tbl}")

if __name__ == "__main__":
    main()
