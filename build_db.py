"""Build the ontology database from the four source systems.

    python build_db.py            # writes data/ontology.db
"""
import os
import sqlite3
import time

import pandas as pd

from bioont import sources
from bioont.resolve import standardize, descriptors, parse_value

DB = os.path.join(os.path.dirname(__file__), "data", "ontology.db")


class Resolver:
    """Maps a (structure, id) pair from any system onto one compound."""

    def __init__(self):
        self.by_key = {}        # parent_inchikey -> compound_id
        self.compounds = []     # rows for the compound table
        self.alias = {}         # id_value -> compound_id
        self.alias_rows = set()
        self.issues = []
        self.stats = {}

    def _new(self, key, smi):
        cid = len(self.compounds) + 1
        self.by_key[key] = cid
        self.compounds.append(dict(compound_id=cid, parent_inchikey=key, parent_smiles=smi,
                                   **descriptors(smi)))
        return cid

    def add_alias(self, cid, id_type, value, source):
        if cid is None or not isinstance(value, str) or not value.strip():
            return
        v = value.strip()
        self.alias.setdefault(v, cid)
        self.alias_rows.add((cid, id_type, v, source))

    def resolve(self, source, raw_smiles, raw_id, create=False):
        """Return (compound_id, method). Structure first, then ID, flag disagreements."""
        key, smi = standardize(raw_smiles)
        id_hit = self.alias.get(str(raw_id).strip()) if isinstance(raw_id, str) else None
        cid, method = None, None
        if key:
            cid = self.by_key.get(key)
            if cid is None and create:
                cid = self._new(key, smi)
                if source != "Design registry":
                    self.issues.append(dict(source=source, raw_id=raw_id, raw_smiles=raw_smiles,
                                            issue="no design record",
                                            detail="compound appears here but was never registered as a design"))
            method = "structure" if cid else None
        if cid and id_hit and id_hit != cid:
            same_skeleton = self.compounds[id_hit - 1]["parent_inchikey"][:14] == key[:14]
            self.issues.append(dict(source=source, raw_id=raw_id, raw_smiles=raw_smiles,
                                    issue="stereo mismatch" if same_skeleton else "ID/structure conflict",
                                    detail=f"ID points to compound {id_hit}, structure to {cid}"))
        if cid is None and id_hit:
            cid, method = id_hit, "id"
        if cid is None:
            self.issues.append(dict(source=source, raw_id=raw_id, raw_smiles=raw_smiles,
                                    issue="unresolved", detail=smi if not key else "new structure, no design record"))
        s = self.stats.setdefault(source, {"structure": 0, "id": 0, "unresolved": 0})
        s[method or "unresolved"] += 1
        return cid, method


def main():
    t0 = time.time()
    R = Resolver()

    # 1. designs define the compound universe
    d = sources.load_designs()
    design_rows = []
    for r in d.itertuples():
        cid, _ = R.resolve("Design registry", r.raw_smiles, r.design_id, create=True)
        if cid is None:
            continue
        R.add_alias(cid, "design_id", r.design_id, "Design registry")
        R.add_alias(cid, "old_design_id", r.old_id, "Design registry")
        R.add_alias(cid, "cdd_name", r.cdd_name, "Design registry")
        design_rows.append(dict(design_id=r.design_id, compound_id=cid, submission=r.submission,
                                creator=r.creator, series=r.series, rationale=r.rationale,
                                notes=r.notes, fragments=r.fragments, inspired_by=r.inspired_by,
                                covalent=int(bool(r.covalent))))
    print(f"designs: {len(design_rows)}  compounds: {len(R.compounds)}  ({time.time()-t0:.0f}s)")

    # 2. orders
    o = sources.load_orders()
    order_rows = []
    for r in o.itertuples():
        cid, how = R.resolve("CRO orders", r.raw_smiles, r.raw_id, create=True)
        if cid:
            R.add_alias(cid, "order_label", r.raw_id, "CRO orders")
            order_rows.append(dict(compound_id=cid, raw_id=r.raw_id, vendor=r.vendor,
                                   order_date=r.order_date.date().isoformat(), comment=r.comment,
                                   source_file=r.source_file, resolved_by=how))
    print(f"orders: {len(order_rows)}/{len(o)}  ({time.time()-t0:.0f}s)")

    # 3. shipments
    s = sources.load_shipments()
    ship_rows = []
    for r in s.itertuples():
        cid, how = R.resolve("CRO shipments", r.raw_smiles, r.raw_id, create=True)
        if cid:
            R.add_alias(cid, "vendor_catalog", r.catalog_id, f"{r.vendor} shipments")
            R.add_alias(cid, "shipment_label", r.raw_id, f"{r.vendor} shipments")
            ship_rows.append(dict(compound_id=cid, raw_id=r.raw_id, catalog_id=r.catalog_id,
                                  vendor=r.vendor, destination=r.destination,
                                  ship_date=r.ship_date.date().isoformat(), purity=r.purity,
                                  salt=r.salt if isinstance(r.salt, str) else None,
                                  source_file=r.source_file, resolved_by=how))
    print(f"shipments: {len(ship_rows)}/{len(s)}  ({time.time()-t0:.0f}s)")

    # 4. assays
    meas = []
    for r in sources.load_biochem().itertuples():
        cid, how = R.resolve("Biochem assay DB", r.raw_smiles, r.raw_id)
        if not cid:
            continue
        ceiling = 99 if r.assay != "Mpro RapidFire MS" else None  # 99 = "inactive" placeholder
        q, v = parse_value(r.raw_value, inactive_ceiling=ceiling)
        meas.append(dict(compound_id=cid, assay=r.assay, endpoint=r.endpoint, qualifier=q,
                         value_um=v, raw_value=str(r.raw_value), batch=None,
                         source_system=r.source_system, resolved_by=how))
    for r in sources.load_antiviral().itertuples():
        cid, how = R.resolve("CDD Vault (antiviral)", r.raw_smiles, r.raw_id)
        if not cid:
            continue
        R.add_alias(cid, "cdd_name", r.raw_id, "CDD Vault")
        q, v = parse_value(r.raw_value)
        meas.append(dict(compound_id=cid, assay=r.assay, endpoint=r.endpoint, qualifier=q,
                         value_um=v, raw_value=str(r.raw_value), batch=str(r.batch),
                         source_system=r.source_system, resolved_by=how))
    print(f"measurements: {len(meas)}  ({time.time()-t0:.0f}s)")

    # write
    if os.path.exists(DB):
        os.remove(DB)
    con = sqlite3.connect(DB)
    con.executescript(open(os.path.join(os.path.dirname(__file__), "bioont", "schema.sql")).read())
    for name, rows in [("compound", R.compounds), ("design", design_rows), ("order_event", order_rows),
                       ("shipment_event", ship_rows), ("measurement", pd.DataFrame(meas).drop_duplicates().to_dict("records")), ("data_issue", R.issues)]:
        pd.DataFrame(rows).to_sql(name, con, if_exists="append", index=False)
    pd.DataFrame(sorted(R.alias_rows), columns=["compound_id", "id_type", "id_value", "source"]) \
        .drop_duplicates(["compound_id", "id_type", "id_value"]).to_sql("identifier", con, if_exists="append", index=False)
    stats = pd.DataFrame(R.stats).T.fillna(0).astype(int)
    stats.index.name = "source"
    stats.to_sql("resolution_stats", con)
    con.commit()
    print(stats)
    print(f"done in {time.time()-t0:.0f}s -> {DB}")


if __name__ == "__main__":
    main()
