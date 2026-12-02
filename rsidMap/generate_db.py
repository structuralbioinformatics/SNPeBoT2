import gzip
import sqlite3
import os

gz_file = "NCBI_Hsapiens_dbSNP155_GRCh37_GRCh38.p13_split_multiallelics_MAF0_0001_ALL_matches.txt.gz"
db_file = "snp_harm.db"

# CRITICAL: Wipe out the old, broken database file from previous failed runs
if os.path.exists(db_file):
    print(f"Removing old database file '{db_file}' to reset column schema...")
    os.remove(db_file)

conn = sqlite3.connect(db_file)
cursor = conn.cursor()

print("Step 1: Reading header and determining delimiter...")
with gzip.open(gz_file, "rt") as f:
    first_line = f.readline().strip()

    # Dynamically detect if the file uses tabs or spaces
    delimiter = "\t" if "\t" in first_line else None
    header = first_line.split(delimiter)

    print("Detected columns:", header)

    # Dynamically create table columns
    columns_sql = ", ".join([f"[{col}] TEXT" for col in header])
    cursor.execute(f"CREATE TABLE snps ({columns_sql})") # Removed 'IF NOT EXISTS' since we fresh-start

    # Prepare insertion query
    placeholders = ", ".join(["?"] * len(header))
    insert_query = f"INSERT INTO snps VALUES ({placeholders})"

    print("Step 2: Importing data into SQLite...")
    batch = []
    batch_size = 100000
    count = 0

    for line in f:
        batch.append(line.strip().split(delimiter))
        if len(batch) >= batch_size:
            cursor.executemany(insert_query, batch)
            conn.commit()
            count += len(batch)
            print(f"  Imported {count:,} rows...")
            batch = []

    if batch:
        cursor.executemany(insert_query, batch)
        conn.commit()

print("Step 3: Creating an index on rsID_build38 for lightning-fast queries...")
# Wrapping column in brackets [] protects against any special characters
cursor.execute("CREATE INDEX IF NOT EXISTS idx_rsid38 ON snps ([rsID_build38])")
conn.commit()

conn.close()
print("Done! Database is completely rebuilt and ready to use.")
