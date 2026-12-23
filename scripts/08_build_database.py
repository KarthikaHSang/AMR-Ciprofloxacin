
import pandas as pd
import sqlite3

from pathlib import Path

# --------------------------------------------------
# 1. DEFINE PROJECT PATHS
# --------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent

TABLES_DIR = BASE_DIR / "results" / "tables"
DATABASE_DIR = BASE_DIR / "data" / "processed"

DATABASE_DIR.mkdir(parents=True, exist_ok=True)

DATABASE_FILE = DATABASE_DIR / "amr_ciprofloxacin.db"


# --------------------------------------------------
# 2. PREVENT ACCIDENTAL OVERWRITING
# --------------------------------------------------

if DATABASE_FILE.exists():
    raise FileExistsError(
        f"Database already exists: {DATABASE_FILE}\n"
        "Please inspect it before deciding whether to replace it."
    )


# --------------------------------------------------
# 3. DEFINE CSV FILES AND SQLITE TABLE NAMES
# --------------------------------------------------

csv_files = {
    "phenotypes_retained": "phenotypes_retained.csv",
    "phenotypes_excluded": "phenotypes_excluded.csv",
    "st_mic_study_36165686": "st_mic_excluded_study.csv",
    "st_mic_by_sequence_type_long": "st_mic_by_sequence_type_long.csv",
    "st_mic_by_sequence_type_wide": "st_mic_by_sequence_type.csv"
}


# --------------------------------------------------
# 4. CONNECT TO SQLITE
# --------------------------------------------------

connection = sqlite3.connect(DATABASE_FILE)

try:

    print("\n--- BUILDING SQLITE DATABASE ---")

    imported_counts = {}

    # --------------------------------------------------
    # 5. IMPORT EACH CSV AS A DATABASE TABLE
    # --------------------------------------------------

    for table_name, filename in csv_files.items():

        csv_path = TABLES_DIR / filename

        if not csv_path.exists():
            raise FileNotFoundError(
                f"Missing CSV file: {csv_path}"
            )

        data = pd.read_csv(
            csv_path,
            dtype=str,
            keep_default_na=False
        )

        data.to_sql(
            table_name,
            connection,
            if_exists="fail",
            index=False
        )

        imported_counts[table_name] = len(data)

        print(
            f"{table_name}: "
            f"{len(data)} records imported"
        )

    # --------------------------------------------------
    # 6. VERIFY DATABASE TABLES
    # --------------------------------------------------

    print("\n--- DATABASE VERIFICATION ---")

    cursor = connection.cursor()

    cursor.execute(
        """
        SELECT name
        FROM sqlite_master
        WHERE type = 'table'
        ORDER BY name;
        """
    )

    tables = [row[0] for row in cursor.fetchall()]

    print("\nTables created:")

    for table in tables:
        print("-", table)

    # --------------------------------------------------
    # 7. VERIFY RECORD COUNTS
    # --------------------------------------------------

    print("\n--- RECORD COUNT CHECK ---")

    for table_name, expected_count in imported_counts.items():

        cursor.execute(
            f'SELECT COUNT(*) FROM "{table_name}"'
        )

        actual_count = cursor.fetchone()[0]

        print(
            f"{table_name}: "
            f"CSV = {expected_count}, "
            f"SQLite = {actual_count}"
        )

        if actual_count != expected_count:
            raise ValueError(
                f"Record count mismatch in {table_name}"
            )

    # --------------------------------------------------
    # 8. INSPECT GENOME ID DATA TYPE
    # --------------------------------------------------

    print("\n--- GENOME ID COLUMN CHECK ---")

    cursor.execute(
        'PRAGMA table_info("phenotypes_retained")'
    )

    columns = cursor.fetchall()

    for column in columns:
        if column[1] == "Genome ID":
            print(
                "Genome ID SQLite type:",
                column[2]
            )

    # --------------------------------------------------
    # 9. FINAL SUMMARY
    # --------------------------------------------------

    print("\n--- DATABASE BUILD COMPLETE ---")

    print("Database location:")
    print(DATABASE_FILE)

    print("Database size:")
    print(f"{DATABASE_FILE.stat().st_size:,} bytes")

finally:
    connection.close()
