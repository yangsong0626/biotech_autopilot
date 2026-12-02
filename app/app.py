"""Project-lead cockpit on top of the ontology DB.

    streamlit run app/app.py
"""
import os
import sqlite3
import sys

import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Draw

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from bioont.resolve import standardize  # noqa: E402

DB = os.path.join(os.path.dirname(__file__), "..", "data", "ontology.db")
st.set_page_config(page_title="Program Cockpit · Mpro", layout="wide")

# Demo TPP for the Mpro program (edit to taste)
TPP = {
    "Mpro IC50 ≤ 0.1 µM": ("Mpro fluorescence", "IC50", "max", 0.1),
    "抗病毒 EC50 ≤ 1 µM": ("antiviral", "EC50", "max", 1.0),
    "细胞毒 CC50 ≥ 20 µM": ("cytotox", "CC50", "min", 20.0),
}


@st.cache_resource
def con():
    return sqlite3.connect(DB, check_same_thread=False)


@st.cache_data
def q(sql, params=()):
    return pd.read_sql(sql, con(), params=params)


def fmt(qual, v):
    if v is None or pd.isna(v):
        return "n.c."
    return f"{'' if qual == '=' else qual}{v:.3g}"


# ---------- shared frames ----------
@st.cache_data
def best_per_compound():
    m = q("select compound_id, assay, endpoint, qualifier, value_um from measurement where value_um is not null")
    m["bucket"] = "other"
    m.loc[m.assay == "Mpro fluorescence", "bucket"] = "Mpro fluorescence"
    m.loc[m.assay.str.startswith("AntiviralCellular"), "bucket"] = "antiviral"
    m.loc[m.endpoint == "CC50", "bucket"] = "cytotox"
    exact = m[m.qualifier.isin(["=", "<"])]
    best = exact.groupby(["compound_id", "bucket"]).value_um.min().unstack()
    cc = m[m.bucket == "cytotox"].groupby("compound_id").value_um.max()  # CC50: '>' values still informative
    best["cytotox"] = cc
    return best


def tpp_flags(best):
    out = pd.DataFrame(index=best.index)
    for label, (bucket, _, kind, thr) in TPP.items():
        col = best.get(bucket)
        if col is None:
            out[label] = None
            continue
        ok = (col <= thr) if kind == "max" else (col >= thr)
        out[label] = ok.astype(object).where(col.notna(), None)
    return out


page = st.sidebar.radio("视图", ["项目总览", "化合物 360", "进度追踪", "数据整合与质量"])
st.sidebar.caption("数据：COVID Moonshot 开源项目（Mpro 抑制剂），被拆成 4 个“企业系统”后重新整合。")

# ======================================================================
if page == "项目总览":
    st.title("Mpro 项目总览")
    k = q("""select (select count(*) from design) designs,
                    (select count(*) from compound) compounds,
                    (select count(distinct compound_id) from order_event) ordered,
                    (select count(distinct compound_id) from shipment_event) received,
                    (select count(distinct compound_id) from measurement) assayed""").iloc[0]
    c = st.columns(5)
    for col, (lab, key) in zip(c, [("设计提交", "designs"), ("独立化合物", "compounds"), ("已下单合成", "ordered"),
                                   ("已到货", "received"), ("有活性数据", "assayed")]):
        col.metric(lab, f"{k[key]:,}")
    st.caption(f"{k.designs - k.compounds:,} 个设计提交其实是重复的分子——不同的人提出了同一个结构。")

    st.subheader("系列 vs TPP")
    best = best_per_compound()
    flags = tpp_flags(best)
    d = q("select compound_id, coalesce(series,'(未归类)') series from design").drop_duplicates("compound_id")
    made = set(q("select distinct compound_id from shipment_event").compound_id)
    d["made"] = d.compound_id.isin(made)
    rows = []
    for s, g in d.groupby("series"):
        ids = g.compound_id
        b = best.reindex(ids)
        f = flags.reindex(ids)
        meets_all = f.fillna(False).all(axis=1).sum()
        rows.append({"系列": s, "设计数": len(g), "已合成": int(g.made.sum()),
                     "最佳 Mpro IC50 (µM)": b.get("Mpro fluorescence", pd.Series()).min(),
                     "最佳抗病毒 EC50 (µM)": b.get("antiviral", pd.Series()).min(),
                     "达到 Mpro 标准": int(f.iloc[:, 0].fillna(False).sum()),
                     "三项全达标": int(meets_all)})
    st.dataframe(pd.DataFrame(rows).sort_values("已合成", ascending=False), hide_index=True,
                 use_container_width=True,
                 column_config={"最佳 Mpro IC50 (µM)": st.column_config.NumberColumn(format="%.3g"),
                                "最佳抗病毒 EC50 (µM)": st.column_config.NumberColumn(format="%.3g")})
    st.caption("TPP（demo 用）：" + "；".join(TPP))

    st.subheader("离 candidate 最近的化合物")
    top = flags.fillna(False).sum(axis=1).rename("达标项").to_frame().join(best).join(
        q("select compound_id, min(design_id) design_id, series from design group by 1").set_index("compound_id"))
    top = top.dropna(subset=["Mpro fluorescence"]).sort_values(["达标项", "Mpro fluorescence"],
                                                              ascending=[False, True]).head(10)
    st.dataframe(top.rename(columns={"Mpro fluorescence": "Mpro IC50", "antiviral": "抗病毒 EC50",
                                     "cytotox": "CC50"})[["design_id", "series", "达标项", "Mpro IC50", "抗病毒 EC50", "CC50"]],
                 hide_index=True, use_container_width=True)

    st.subheader("每月合成通量")
    o = q("select substr(order_date,1,7) m, count(distinct compound_id) n from order_event group by 1")
    s = q("select substr(ship_date,1,7) m, count(distinct compound_id) n from shipment_event group by 1")
    flow = o.set_index("m").rename(columns={"n": "下单"}).join(s.set_index("m").rename(columns={"n": "到货"}), how="outer").fillna(0)
    st.bar_chart(flow, stack=False)

# ======================================================================
elif page == "化合物 360":
    st.title("化合物 360")
    st.caption("输入任意系统里的名字：设计 ID、旧格式 ID、CDD 编号（CVD-…）、供应商编号（Z…）、或 SMILES")
    query = st.text_input("搜索", "MAT-POS-e194df51-1")
    cid = None
    if query:
        hit = q("select compound_id from identifier where id_value = ? limit 1", (query.strip(),))
        if len(hit):
            cid = int(hit.compound_id[0])
        else:
            key, _ = standardize(query)
            if key:
                h = q("select compound_id from compound where parent_inchikey = ?", (key,))
                cid = int(h.compound_id[0]) if len(h) else None
    if cid is None:
        st.warning("没找到。试试 MAT-POS-e194df51-1、CVD-0002707 或一个 SMILES。")
        st.stop()

    c = q("select * from compound where compound_id = ?", (cid,)).iloc[0]
    left, right = st.columns([1, 2])
    with left:
        mol = Chem.MolFromSmiles(c.parent_smiles)
        if mol is not None:
            st.image(Draw.MolToImage(mol, size=(420, 320)), use_container_width=True)
        st.code(c.parent_smiles, language=None)
        st.write(f"MW {c.mw} · cLogP {c.clogp} · TPSA {c.tpsa} · HBD {c.hbd} · HBA {c.hba}")
    with right:
        ids = q("select id_type, id_value, source from identifier where compound_id = ?", (cid,))
        st.subheader(f"它在各系统里的 {len(ids)} 个名字")
        st.dataframe(ids, hide_index=True, use_container_width=True)

    st.subheader("设计假设")
    des = q("select * from design where compound_id = ?", (cid,))
    if des.empty:
        st.info("没有设计记录——这个分子是直接下单或测试的（比如参比化合物）。")
    for r in des.itertuples():
        with st.expander(f"{r.design_id} · {r.creator or '匿名'} · 系列：{r.series or '未归类'}", expanded=True):
            st.write(r.rationale or "（没有写设计理由）")
            if r.inspired_by:
                parents = [p.strip() for p in r.inspired_by.split(",") if p.strip()]
                st.caption("灵感来源：" + "、".join(parents[:12]))

    st.subheader("时间线")
    ev = pd.concat([
        q("select order_date date, '下单 → ' || vendor event, source_file source from order_event where compound_id=?", (cid,)),
        q("select ship_date date, '到货 ' || vendor || ' → ' || coalesce(destination,'?') || "
          "coalesce(' · 纯度 ' || round(purity,1) || '%','') event, source_file source from shipment_event where compound_id=?", (cid,)),
    ]).sort_values("date")
    if len(ev):
        st.dataframe(ev, hide_index=True, use_container_width=True)
    else:
        st.write("还没有合成记录。")

    st.subheader("实验数据")
    m = q("select assay, endpoint, qualifier, value_um, raw_value, batch, source_system from measurement where compound_id=?", (cid,))
    if len(m):
        m["结果 (µM)"] = [fmt(a, b) for a, b in zip(m.qualifier, m.value_um)]
        st.dataframe(m[["assay", "endpoint", "结果 (µM)", "raw_value", "batch", "source_system"]],
                     hide_index=True, use_container_width=True)
        st.caption("raw_value 是源系统里的原文；“结果”是统一单位和限定符之后的值。")
    else:
        st.write("还没有实验数据。")

# ======================================================================
elif page == "进度追踪":
    st.title("我的化合物在哪？")
    o = q("select compound_id, vendor, min(order_date) ordered from order_event group by 1, 2")
    s = q("select compound_id, min(ship_date) shipped from shipment_event group by 1")
    assayed = set(q("select distinct compound_id from measurement").compound_id)
    t = o.merge(s, on="compound_id", how="left")
    t["ordered"] = pd.to_datetime(t.ordered)
    t["shipped"] = pd.to_datetime(t.shipped)
    t.loc[t.shipped < t.ordered, "shipped"] = pd.NaT  # shipment predates this order: different batch

    dates = sorted(t.ordered.dt.date.unique())
    as_of = st.select_slider("站在哪一天看（回放项目历史）", options=dates, value=dates[len(dates) // 2])
    as_of = pd.Timestamp(as_of)
    view = t[t.ordered <= as_of].copy()
    view["状态"] = "未到货"
    view.loc[view.shipped <= as_of, "状态"] = "已到货"
    view["已等待天数"] = (as_of - view.ordered).dt.days
    waiting = view[view.状态 == "未到货"]

    c = st.columns(4)
    c[0].metric("累计下单", f"{len(view):,}")
    c[1].metric("已到货", f"{(view.状态 == '已到货').sum():,}")
    c[2].metric("在途（≤ 60 天）", f"{(waiting.已等待天数 <= 60).sum():,}")
    c[3].metric("超过 60 天未到（可能失败或取消）", f"{(waiting.已等待天数 > 60).sum():,}")

    st.subheader("卡住的化合物（等得最久的）")
    st.caption("合成中位周期约 30 天；超过 60 天还没到的，多半是合成失败或订单取消，但源数据里没人记录——这正是 PL 需要被提醒的。")
    ids = q("select compound_id, min(design_id) design_id from design group by 1")
    w = waiting.merge(ids, on="compound_id", how="left").sort_values("已等待天数", ascending=False)
    st.dataframe(w.assign(ordered=w.ordered.dt.date)[["design_id", "vendor", "ordered", "已等待天数"]].head(30), hide_index=True, use_container_width=True)

    st.subheader("各供应商的合成周期（下单 → 到货，天）")
    done = t.dropna(subset=["shipped"]).copy()
    done["days"] = (done.shipped - done.ordered).dt.days
    st.dataframe(done.groupby("vendor").days.describe()[["count", "50%", "75%", "max"]]
                 .rename(columns={"50%": "中位数", "75%": "P75"}).round(0), use_container_width=True)
    st.caption(f"到货后有活性数据的比例：{done.compound_id.isin(assayed).mean():.0%}")

# ======================================================================
else:
    st.title("数据整合与质量")
    st.write("四个源系统各说各话：ID 格式不同、列名几十种、盐型、凯库勒式 SMILES、用 99 代表“无活性”……"
             "下面是把它们对齐到同一个化合物上的结果。")
    stats = q("select * from resolution_stats")
    st.dataframe(stats.rename(columns={"structure": "按结构对齐", "id": "按 ID 对齐", "unresolved": "无法对齐"}),
                 hide_index=True, use_container_width=True)
    multi = q("select count(*) n from (select compound_id from identifier group by 1 having count(*) >= 4)").n[0]
    st.metric("在 4 个以上名字下出现的化合物", f"{multi:,}")

    st.subheader("发现的问题")
    iss = q("select issue, source, count(*) n from data_issue group by 1, 2 order by n desc")
    st.dataframe(iss, hide_index=True, use_container_width=True)
    st.markdown("""
- **stereo mismatch**：标签对应的是一个立体异构体，实际到货的是另一个（或消旋体）
- **ID/structure conflict**：标签和结构对不上，指向两个不同的分子，需要人工核实
- **no design record**：下单或测试过，但没有设计记录，所以不知道当初为什么做
- **unresolved**：结构无法解析，也没有可用的 ID
""")
    kind = st.selectbox("查看明细", iss.issue.unique())
    st.dataframe(q("select source, raw_id, raw_smiles, detail from data_issue where issue = ? limit 200", (kind,)),
                 hide_index=True, use_container_width=True)
