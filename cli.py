#!/usr/bin/env python3
"""
VoltPulse DGA v2.0 — Command-Line Interface & SQLite Substation Historian
"""
import argparse
import csv
import json
import os
import sqlite3
import http.server
import socketserver
from gridpulse_engine.dga_diagnostics import evaluate_transformer_dga


def init_db(db_path: str):
    conn = sqlite3.connect(db_path)
    cur = conn.cursor()
    cur.execute("""
        CREATE TABLE IF NOT EXISTS transformer_evaluations (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            transformer_id TEXT NOT NULL,
            substation TEXT NOT NULL,
            fluid_type TEXT NOT NULL,
            sample_date TEXT NOT NULL,
            ieee_status INTEGER NOT NULL,
            duval_t1_zone TEXT NOT NULL,
            duval_p1_zone TEXT NOT NULL,
            pentagon2_subtype TEXT NOT NULL,
            dp_chendong REAL NOT NULL,
            health_index REAL NOT NULL,
            sha256_manifest TEXT NOT NULL,
            report_json TEXT NOT NULL,
            created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
        )
    """)
    conn.commit()
    return conn


def process_csv(csv_path: str, db_path: str = None, json_out: str = None):
    conn = init_db(db_path) if db_path else None
    reports = []
    print("=" * 118)
    print(f"{'ASSET ID':<15} | {'FLUID':<18} | {'IEEE':<8} | {'T1':<4} | {'P1 / SUBTYPE':<22} | {'DP':<6} | {'HI':<5} | {'SEVERITY'}")
    print("=" * 118)

    with open(csv_path, "r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            tid = row["transformer_id"].strip()
            substation = row.get("substation", "Substation").strip()
            gases = {
                "H2": float(row["H2"]),
                "CH4": float(row["CH4"]),
                "C2H6": float(row["C2H6"]),
                "C2H4": float(row["C2H4"]),
                "C2H2": float(row["C2H2"]),
                "CO": float(row["CO"]),
                "CO2": float(row["CO2"]),
            }
            rep = evaluate_transformer_dga(
                gases_ppm=gases,
                age_band=row.get("age_band", "10_30").strip(),
                o2_n2_regime=row.get("o2_n2_regime", "le_0.2").strip(),
                fluid_type=row.get("fluid_type", "mineral_oil").strip(),
                furan_2fal_ppm=float(row.get("furan_2fal_ppm", 0.15)),
                moisture_ppm=float(row.get("moisture_ppm", 12.0)),
                bdv_kv=float(row.get("bdv_kv", 65.0)),
            )
            rep["transformer_id"] = tid
            rep["substation"] = substation
            rep["sample_date"] = row.get("sample_date", "2026-03-01").strip()
            reports.append(rep)

            t1_zone = rep["duval_triangle_1"]["zone"]
            p1_sub = rep["duval_pentagon_1"]["pentagon2_subtype"][:22]
            dp = rep["cellulose_dp"]["dp_chendong"]
            hi = rep["health_index"]
            st = rep["ieee_status"]
            print(
                f"{tid:<15} | {rep['fluid_type']:<18} | Status {st:<1} | {t1_zone:<4} | "
                f"{p1_sub:<22} | {dp:<6.1f} | {hi:<5.1f} | {rep['severity']}"
            )
            if conn:
                conn.execute(
                    """
                    INSERT INTO transformer_evaluations (
                        transformer_id, substation, fluid_type, sample_date,
                        ieee_status, duval_t1_zone, duval_p1_zone, pentagon2_subtype,
                        dp_chendong, health_index, sha256_manifest, report_json
                    ) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                    """,
                    (
                        tid,
                        substation,
                        rep["fluid_type"],
                        rep["sample_date"],
                        st,
                        t1_zone,
                        rep["duval_pentagon_1"]["zone"],
                        rep["duval_pentagon_1"]["pentagon2_subtype"],
                        dp,
                        hi,
                        rep["sha256_manifest"],
                        json.dumps(rep),
                    ),
                )

    if conn:
        conn.commit()
        conn.close()
    print("=" * 118)
    if json_out:
        with open(json_out, "w", encoding="utf-8") as jf:
            json.dump(reports, jf, indent=2)
        print(f"Saved {len(reports)} diagnostic reports to {json_out}")
    return reports


def main():
    parser = argparse.ArgumentParser(description="VoltPulse DGA v2.0 CLI & Substation Historian")
    parser.add_argument("--csv", help="Path to substation DGA fleet CSV file")
    parser.add_argument("--db", default="gridpulse_substation.db", help="SQLite historian database path")
    parser.add_argument("--json-out", help="Optional path to export full JSON diagnostic reports")
    parser.add_argument("--serve", type=int, help="Serve the interactive web workbench on the specified port")
    args = parser.parse_args()

    if args.csv:
        process_csv(args.csv, args.db, args.json_out)
    if args.serve:
        web_dir = os.path.dirname(os.path.abspath(__file__))
        os.chdir(web_dir)
        handler = http.server.SimpleHTTPRequestHandler
        with socketserver.TCPServer(("", args.serve), handler) as httpd:
            print(f"Serving VoltPulse DGA v2.0 at http://localhost:{args.serve}/gridpulse_dga.html")
            httpd.serve_forever()


if __name__ == "__main__":
    main()
