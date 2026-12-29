#!/usr/bin/env python3
import argparse
import getpass
import re
import smtplib
import time
from datetime import datetime
from email.message import EmailMessage
from pathlib import Path
import pandas as pd

NCBI_TO = "gb-sub@ncbi.nlm.nih.gov"

def read_batch_status(bdir, bname):
    val_sum = bdir / f"{bname}_val_summary.tsv"
    if val_sum.exists():
        df = pd.read_csv(val_sum, sep="\t")
        if not df.empty:
            n_seqs = int(df.iloc[0].get("n_seqs", 0))
            n_err = int(df.iloc[0].get("errors", 0))
            return n_seqs, (n_err == 0), n_err
    tsv = bdir / f"{bname}_source_modifiers.tsv"
    n_seqs = len(pd.read_csv(tsv, sep="\t")) if tsv.exists() else 0
    val_p = bdir / f"{bname}.val"
    n_err = 0
    if val_p.exists():
        txt = val_p.read_text(errors="ignore")
        n_err = len(re.findall(r"^(?:Error|Reject|Fatal):.*$", txt, flags=re.I | re.M))
    return n_seqs, (n_err == 0), n_err

def discover_batches(sqn_root, filter_name=None, skip_pattern=None):
    batches = []
    for bdir in sorted(p for p in sqn_root.iterdir() if p.is_dir() and not p.name.startswith("99_")):
        bname = bdir.name
        if filter_name and filter_name not in bname:
            continue
        if skip_pattern and skip_pattern in bname:
            continue
        sqn = bdir / f"{bname}.sqn"
        if not sqn.exists():
            continue
        n_seqs, ok, n_err = read_batch_status(bdir, bname)
        batches.append({
            "batch_name": bname,
            "sqn_path": sqn,
            "size_kb": round(sqn.stat().st_size / 1024.0, 1),
            "n_seqs": n_seqs,
            "val_ok": ok,
            "val_errors": n_err,
        })
    return batches

def build_email(sender, binfo, release_note):
    msg = EmailMessage()
    msg["From"] = sender
    msg["To"] = NCBI_TO
    msg["Subject"] = f"GenBank table2asn submission: {binfo['batch_name']} ({binfo['n_seqs']} sequences)"
    msg.set_content(
        f"Dear GenBank Submissions Team,\n\n"
        f"Please find attached our validated table2asn (.sqn) submission file:\n"
        f"- Batch: {binfo['batch_name']}\n"
        f"- Number of sequences: {binfo['n_seqs']}\n"
        f"- Release preference: {release_note}\n\n"
        f"Contact email: {sender}\n"
    )
    msg.add_attachment(
        binfo["sqn_path"].read_bytes(),
        maintype="application",
        subtype="octet-stream",
        filename=binfo["sqn_path"].name,
    )
    return msg

def append_log(log_tsv, row_dict):
    df_new = pd.DataFrame([row_dict])
    if log_tsv.exists():
        df_out = pd.concat([pd.read_csv(log_tsv, sep="\t"), df_new], ignore_index=True)
    else:
        df_out = df_new
    df_out.to_csv(log_tsv, sep="\t", index=False)

def main():
    ap = argparse.ArgumentParser(description="Email validated table2asn .sqn files to NCBI GenBank (gb-sub@ncbi.nlm.nih.gov).")
    ap.add_argument("--sqn-dir", required=True, help="Directory containing per-batch .sqn folders (e.g., results/run_xxx/05_sqn)")
    ap.add_argument("--sender", required=True, help="Gmail sender address matching template.sbt contact email")
    ap.add_argument("--batch", help="Substring filter to target one batch")
    ap.add_argument("--skip", help="Substring filter to skip a batch")
    ap.add_argument("--release", default="Release immediately upon processing", help="Release preference note")
    ap.add_argument("--send", action="store_true", help="Send via Gmail SMTP (omit for safe dry-run)")
    args = ap.parse_args()

    sqn_root = Path(args.sqn_dir)
    if not sqn_root.exists():
        raise SystemExit(f"ERROR: --sqn-dir does not exist: {sqn_root}")

    batches = discover_batches(sqn_root, args.batch, args.skip)
    if not batches:
        raise SystemExit("No matching .sqn batches found.")

    print(f"=== {'LIVE SEND' if args.send else 'DRY RUN'} MODE ({len(batches)} batch(es) -> {NCBI_TO}) ===")
    for b in batches:
        flag = "OK" if b["val_ok"] else f"BLOCKED({b['val_errors']} errors)"
        print(f"  - {b['batch_name']}: {b['n_seqs']} seqs, {b['size_kb']} KB, validation={flag}")

    if any(not b["val_ok"] for b in batches):
        raise SystemExit("ERROR: Fix validation errors before sending.")
    if not args.send:
        print("\nDry run complete. Pass --send to dispatch via Gmail SMTP.")
        return

    if input(f"\nType YES to email {len(batches)} .sqn file(s) to {NCBI_TO} from {args.sender}: ").strip() != "YES":
        raise SystemExit("Aborted by user.")

    app_pw = getpass.getpass(f"Enter 16-char Gmail App Password for {args.sender}: ").strip()
    if not app_pw:
        raise SystemExit("Aborted: empty password.")

    log_tsv = sqn_root / "EMAIL_SUBMISSION_LOG.tsv"
    with smtplib.SMTP_SSL("smtp.gmail.com", 465, timeout=30) as smtp:
        smtp.login(args.sender, app_pw)
        for idx, b in enumerate(batches, 1):
            smtp.send_message(build_email(args.sender, b, args.release))
            ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
            print(f"[{idx}/{len(batches)}] SENT: {b['sqn_path'].name} ({b['n_seqs']} seqs, {b['size_kb']} KB)")
            append_log(log_tsv, {
                "sent_at": ts, "batch_name": b["batch_name"], "n_seqs": b["n_seqs"],
                "size_kb": b["size_kb"], "recipient": NCBI_TO, "sender": args.sender, "status": "EMAILED"
            })
            if idx < len(batches):
                time.sleep(5)
    print(f"\nSubmission log updated at: {log_tsv}")

if __name__ == "__main__":
    main()
