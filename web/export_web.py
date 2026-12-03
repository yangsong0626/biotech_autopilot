"""Flatten the ontology DB into one JSON the static cockpit can load.

    python web/export_web.py        # writes web/data.json

Only compounds with an order, shipment or measurement are exported: the other
~16k are design-stage only and would triple the payload for nothing.
"""
import json
import math
import os
import sqlite3
import sys

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DB = os.path.join(ROOT, "data", "ontology.db")
OUT = os.path.join(ROOT, "web", "data.json")
SUBMISSIONS = os.path.join(ROOT, "data", "moonshot", "covid_submissions_all_info.csv")

WARHEADS = [("Chloroacetamide", "氯乙酰胺"), ("Acrylamide", "丙烯酰胺"),
            ("Vinylsulfonamide", "乙烯基磺酰胺"), ("Nitrile", "腈")]


def clean(x):
    """json.dump writes bare NaN, which JSON.parse rejects."""
    if isinstance(x, float) and math.isnan(x):
        return None
    if isinstance(x, list):
        return [clean(i) for i in x]
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    return x


def main():
    if not os.path.exists(DB):
        sys.exit(f"{DB} not found — run `python build_db.py` first.")
    con = sqlite3.connect(DB)
    Q = lambda s: pd.read_sql(s, con)

    active = set(Q("""select compound_id from order_event
                      union select compound_id from shipment_event
                      union select compound_id from measurement""").compound_id)
    comp = Q("select * from compound").set_index("compound_id")
    des = Q("select * from design")
    ali = Q("select * from identifier")
    ev = pd.concat([
        Q("select compound_id, order_date d, 'o' t, vendor v, null dest, null p from order_event"),
        Q("select compound_id, ship_date d, 's' t, vendor v, destination dest, purity p from shipment_event"),
    ])
    meas = Q("select * from measurement")

    # warhead + rotatable bonds come from the design registry, keyed by design_id
    src = pd.read_csv(SUBMISSIONS, usecols=["CID", "Acrylamide", "Chloroacetamide",
                                            "Vinylsulfonamide", "Nitrile", "Rotatable Bonds"],
                      low_memory=False).drop_duplicates("CID").set_index("CID")

    out = []
    for cid in sorted(active):
        c = comp.loc[cid]
        d = des[des.compound_id == cid]
        r = d.iloc[0] if len(d) else None
        rationale = next((x for x in d.rationale if isinstance(x, str) and x.strip()), "") if len(d) else ""
        inspired = []
        if r is not None and isinstance(r.inspired_by, str):
            inspired = [x.strip() for x in r.inspired_by.split(",") if x.strip()][:8]

        rb, wh = None, None
        for did in d.design_id:
            if did in src.index:
                row = src.loc[did]
                if rb is None and pd.notna(row["Rotatable Bonds"]):
                    rb = int(row["Rotatable Bonds"])
                for col, zh in WARHEADS:
                    if bool(row[col]):
                        wh = zh
                        break
                if wh:
                    break

        mol = Chem.MolFromSmiles(c.parent_smiles)
        e = ev[ev.compound_id == cid].drop_duplicates().sort_values("d")
        mm = meas[meas.compound_id == cid]

        out.append(dict(
            i=int(cid), smi=c.parent_smiles, mw=c.mw, lp=c.clogp, ts=c.tpsa,
            ha=mol.GetNumHeavyAtoms() if mol else None, rb=rb, wh=wh,
            se=(r.series if r is not None and isinstance(r.series, str) else None),
            ds=list(d.design_id), cr=(r.creator if r is not None else None) or None,
            ra=rationale[:700], ins=inspired,
            al=[[a.id_type, a.id_value, a.source] for a in ali[ali.compound_id == cid].itertuples()],
            ev=[[x.d, x.t, x.v, x.dest, None if pd.isna(x.p) else round(x.p, 1)] for x in e.itertuples()],
            m=[[x.assay, x.endpoint, x.qualifier,
                None if pd.isna(x.value_um) else float("%.4g" % x.value_um),
                x.raw_value[:24], x.batch, x.source_system] for x in mm.itertuples()],
        ))

    meta = dict(
        kpi=json.loads(Q("""select (select count(*) from design) designs,
            (select count(*) from compound) compounds,
            (select count(distinct compound_id) from order_event) ordered,
            (select count(distinct compound_id) from shipment_event) received,
            (select count(distinct compound_id) from measurement) assayed""").iloc[0].to_json()),
        series=Q("select coalesce(series,'(未归类)') s, count(*) n from design group by 1").values.tolist(),
        stats=Q("select * from resolution_stats").values.tolist(),
        issues=Q("select issue, source, count(*) n from data_issue group by 1,2 order by n desc").values.tolist(),
        samples={k: pd.read_sql("select source, raw_id, raw_smiles, detail from data_issue "
                                "where issue=? limit 40", con, params=(k,)).values.tolist()
                 for k in Q("select distinct issue from data_issue").issue},
        multi=int(Q("select count(*) n from (select compound_id from identifier group by 1 having count(*)>=4)").n[0]),
    )

    with open(OUT, "w") as f:
        json.dump(clean(dict(meta=meta, c=out)), f, ensure_ascii=False,
                  separators=(",", ":"), allow_nan=False, default=str)
    print(f"{len(out)} compounds -> {OUT} ({os.path.getsize(OUT)/1048576:.1f} MB)")


if __name__ == "__main__":
    main()
