import sys
import time
import os
import requests
import sqlite3
from pathlib import Path
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

SequenceFile = sys.argv[1]
tf = sys.argv[2]
jobid = sys.argv[3]
inputtype = sys.argv[4]

# Configure database path (Make sure this points to your generated db)
DB_PATH = "rsidMap/snp_harm.db"

# Ensure the output directory exists to prevent FileNotFoundError
output_dir = f"Output_{jobid}"
os.makedirs(output_dir, exist_ok=True)

# Use a session with an automatic retry strategy for the remaining sequence requests
session = requests.Session()
retries = Retry(
    total=5,                  # Retry up to 5 times
    backoff_factor=1,         # Wait 1s, 2s, 4s, 8s, 16s between retries
    status_forcelist=[429, 500, 502, 503, 504],
    raise_on_status=False
)
adapter = HTTPAdapter(max_retries=retries)
session.mount("https://", adapter)
session.mount("http://", adapter)

session.headers.update({
    "User-Agent": "Python-Ensembl-BatchClient/1.0"
})

def rsid_to_sequences(rsid, db_cursor):
    print("Getting " + rsid, file=sys.stderr)

    # Query your local database for hg38 coordinates
    db_cursor.execute("SELECT * FROM snps WHERE rsID_build38 = ? OR rsID_build37 = ? LIMIT 1", (rsid, rsid))
    row = db_cursor.fetchone()

    if not row:
        raise ValueError(f"Could not find valid mapping data for rsid: {rsid} in local database")

    chrom = row["CHR_build38"]
    try:
        pos = int(row["BP_build38"])
    except (TypeError, ValueError):
        raise ValueError(f"Invalid coordinate positioning for rsid: {rsid} in database")

    ref = row["REF_build38"].upper()

    # The database splits multiallelic items or lists alternates.
    # Clean up standard comma-separated text formatting if present.
    alt_raw = row["ALT_build38"]
    alts = [a.strip().upper() for a in alt_raw.split(",") if a.strip()]

    ref_string = "" if ref == "-" else ref

    fetch_start = pos - 40
    fetch_end = pos + 80
    seq_url = f"https://rest.ensembl.org/sequence/region/human/{chrom}:{fetch_start}..{fetch_end}:1"

    # Request text/plain sequence layout from Ensembl
    r = session.get(seq_url, headers={"Content-Type": "text/plain"}, timeout=10)
    if r.status_code != 200:
        raise ValueError(f"Ensembl sequence API error {r.status_code} for rsid: {rsid}")

    full_genomic_pocket = r.text.strip().upper()
    ref_start_idx = 40

    results = []
    for alt in alts:
        alt_string = "" if alt == "-" else alt

        if not all(c in {"A", "C", "G", "T"} for c in alt_string):
             continue

        # 1. Ref Sequence
        ref_flank_upstream = full_genomic_pocket[ref_start_idx - 25 : ref_start_idx]
        ref_needed_downstream = 51 - 25 - len(ref_string)
        ref_flank_downstream = full_genomic_pocket[ref_start_idx + len(ref_string) : ref_start_idx + len(ref_string) + ref_needed_downstream]
        ref_seq = ref_flank_upstream + ref_string + ref_flank_downstream

        # 2. Alt Sequence
        alt_flank_upstream = full_genomic_pocket[ref_start_idx - 25 : ref_start_idx]
        alt_needed_downstream = 51 - 25 - len(alt_string)
        alt_flank_downstream = full_genomic_pocket[ref_start_idx + len(alt_string) : ref_start_idx + len(alt_string) + alt_needed_downstream]
        alt_seq = alt_flank_upstream + alt_string + alt_flank_downstream

        id_ref = ref if ref != "" else "-"
        id_alt = alt if alt != "" else "-"

        results.append({
            "snp_id": f"{rsid}-{id_ref}>{id_alt}",
            "chrom": chrom,
            "pos": pos,
            "ref_seq": ref_seq,
            "alt_seq": alt_seq,
            "ref": id_ref,
            "alt": id_alt
        })
    return results

try:
    # Open the database connection once outside loops for optimal performance
    database = Path(DB_PATH).resolve()
    if not database.is_file():
        raise FileNotFoundError(f"{DB_PATH} is missing. Build the rsID database as described in README.md.")
    conn = sqlite3.connect(database.as_uri() + "?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    cursor = conn.cursor()

    seq_path = os.path.join(output_dir, "ASB_seqs.in")

    if inputtype == "file":
        with open(seq_path, "w") as wd, open(SequenceFile, "r") as fd:
            for raw_rsid in fd:
                rsid = raw_rsid.strip()
                if not rsid or rsid.startswith("#"):
                    continue
                try:
                    results = rsid_to_sequences(rsid, cursor)
                except Exception as err:
                    print(f"Could not get {rsid}: {err}", file=sys.stderr)
                    continue

                for result in results:
                    wd.write(
                        f"{tf}\t"
                        f"{result['ref_seq']}\t"
                        f"{result['alt_seq']}\t"
                        f"chr{result['chrom']}-{result['pos']}-{result['ref']}-{result['alt']}-{tf}-{rsid}\n"
                    )
                # Reduced sleep time since we are no longer pounding Ensembl's rate limit for variant tracking
                time.sleep(0.01)

    else:
        results = rsid_to_sequences(SequenceFile.strip(), cursor)
        with open(seq_path, "w") as out:
            for result in results:
                out.write(
                    f"{tf}\t"
                    f"{result['ref_seq']}\t"
                    f"{result['alt_seq']}\t"
                    f"chr{result['chrom']}-{result['pos']}-{result['ref']}-{result['alt']}-{tf}-{SequenceFile}\n"
                )
    if os.path.getsize(seq_path) == 0:
        raise ValueError(f"No usable sequences generated from {SequenceFile}")
    print(seq_path)

except Exception as e:
    sys.exit(f"Failed processing {SequenceFile}: {e}")
finally:
    # Always ensure cleanup of open connections
    if 'conn' in locals():
        conn.close()
