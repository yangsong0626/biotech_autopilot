"""Source adapters. Each one reads a messy upstream system and emits tidy records.

We treat the Moonshot repo as four separate "enterprise systems":
  1. Design registry   (PostEra submissions: who designed what, and why)
  2. CRO orders        (~100 order sheets, ~40 different column layouts)
  3. CRO shipments     (~600 shipment sheets; vendor IDs, salts, kekulized SMILES)
  4. Assay results     (biochemical Mpro assays + a CDD Vault antiviral export)
"""
import glob
import os
import re

import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), "..", "data", "moonshot")


def _p(*parts):
    return os.path.join(ROOT, *parts)


def _date_vendor(folder):
    m = re.match(r"(\d{8})_([a-z]+)_(order|shipment)", os.path.basename(folder))
    if not m:
        return None, None
    return pd.to_datetime(m.group(1), format="%Y%m%d"), m.group(2)


def _first_col(df, names):
    low = {c.strip().lower(): c for c in df.columns}
    for n in names:
        if n.lower() in low:
            return df[low[n.lower()]]
    return pd.Series([None] * len(df), index=df.index)


# 1. Design registry ---------------------------------------------------------
def load_designs():
    cols = ["SMILES", "CID", "CID (old format)", "creator", "rationale",
            "Submission Notes", "fragments", "series", "inspired_by", "CDD_name",
            "Covalent Fragment"]
    df = pd.read_csv(_p("covid_submissions_all_info.csv"), usecols=cols, low_memory=False)
    df = df.rename(columns={"SMILES": "raw_smiles", "CID": "design_id",
                            "CID (old format)": "old_id", "Submission Notes": "notes",
                            "CDD_name": "cdd_name", "Covalent Fragment": "covalent"})
    df = df.drop_duplicates("design_id")
    df["submission"] = df["design_id"].str.rsplit("-", n=1).str[0]
    df["creator"] = df["creator"].fillna("").str.split(",").str[0].str.strip()
    return df


# 2. CRO orders -----------------------------------------------------------------
def load_orders():
    rows = []
    for folder in sorted(glob.glob(_p("orders", "*_order"))):
        date, vendor = _date_vendor(folder)
        for f in glob.glob(os.path.join(folder, "*.csv")):
            try:
                df = pd.read_csv(f, encoding_errors="ignore")
            except Exception:  # noqa: BLE001
                continue
            out = pd.DataFrame({
                "raw_smiles": _first_col(df, ["SMILES"]),
                "raw_id": _first_col(df, ["CID", "Moonshot ID", "Name", "ID"]),
                "comment": _first_col(df, ["Comments", "comments", "Comment", "Notes"]),
            })
            out["vendor"], out["order_date"], out["source_file"] = vendor, date, os.path.basename(f)
            rows.append(out)
    df = pd.concat(rows, ignore_index=True)
    return df[df.raw_smiles.notna() | df.raw_id.notna()]


# 3. CRO shipments --------------------------------------------------------------
def load_shipments():
    rows = []
    for folder in sorted(glob.glob(_p("shipments", "*_shipment"))):
        date, vendor = _date_vendor(folder)
        for f in glob.glob(os.path.join(folder, "*.csv")):
            try:
                df = pd.read_csv(f, encoding_errors="ignore")
            except Exception:  # noqa: BLE001
                continue
            m = re.search(r"_to_([a-z]+)", os.path.basename(f))
            out = pd.DataFrame({
                "raw_smiles": _first_col(df, ["SMILES"]),
                "raw_id": _first_col(df, ["external_ID", "shipment_ID", "Code"]),
                "catalog_id": _first_col(df, ["catalog_ID"]),
                "purity": pd.to_numeric(_first_col(df, ["purity"]), errors="coerce"),
                "salt": _first_col(df, ["Salt_Name"]),
            })
            out["vendor"], out["ship_date"] = vendor, date
            out["destination"] = m.group(1) if m else None
            out["source_file"] = os.path.basename(f)
            rows.append(out)
    df = pd.concat(rows, ignore_index=True)
    return df[df.raw_smiles.notna() | df.raw_id.notna()]


# 4. Assay results --------------------------------------------------------------
BIOCHEM = {
    "f_avg_IC50": ("Mpro fluorescence", "IC50"),
    "r_avg_IC50": ("Mpro RapidFire MS", "IC50"),
    "trypsin_IC50": ("Trypsin counter-screen", "IC50"),
}


def load_biochem():
    df = pd.read_csv(_p("covid_submissions_all_info.csv"),
                     usecols=["SMILES", "CID"] + list(BIOCHEM), low_memory=False)
    long = df.melt(id_vars=["SMILES", "CID"], var_name="col", value_name="raw_value").dropna()
    long["assay"] = long.col.map(lambda c: BIOCHEM[c][0])
    long["endpoint"] = long.col.map(lambda c: BIOCHEM[c][1])
    long["source_system"] = "Biochem assay DB"
    return long.rename(columns={"SMILES": "raw_smiles", "CID": "raw_id"}).drop(columns="col")


def load_antiviral():
    x = pd.read_excel(_p("antiviral_data.xlsx"))
    keep = [c for c in x.columns if (": Avg IC50" in c or "CC50" in c or "Cytotox" in c)
            and "Standard Deviation" not in c and "Count" not in c and "Plot" not in c]
    long = x.melt(id_vars=["SMILES", "Molecule Name", "Canonical PostEra ID", "Batch Name"],
                  value_vars=keep, var_name="col", value_name="raw_value").dropna(subset=["raw_value"])
    long = long[long.raw_value.astype(str).str.strip() != ""]
    long["assay"] = long.col.str.split(":").str[0].str.strip()
    long["endpoint"] = long.col.map(lambda c: "CC50" if ("CC50" in c or "Cytotox" in c) else "EC50")
    long["source_system"] = "CDD Vault (antiviral)"
    return long.rename(columns={"SMILES": "raw_smiles", "Molecule Name": "raw_id",
                                "Canonical PostEra ID": "alt_id", "Batch Name": "batch"}).drop(columns="col")
