# Biotech Autopilot — one data layer across a drug discovery program

Drug discovery data sits in separate systems that don't agree with each other: the registry, the CRO's spreadsheets, the assay database, the ELN. A project lead who wants a straight answer about one compound has to ask four people.

This demo takes one real program's data, splits it into four separate "enterprise systems", then pulls it back together into a single ontology — one object per compound, every name it goes by, every measurement, every decision. On top of that sits a cockpit for a project lead: where the program stands, which compounds need work, what to do about each one, and who to send it to.

Data: [COVID Moonshot](https://github.com/postera-ai/COVID_moonshot_submissions), an open-science SARS-CoV-2 Mpro inhibitor program (MIT license). Its data is messy in the same ways a company's internal data is, so nothing had to be faked.

![cockpit](docs/overview.png)

## The four source systems

| System | Content | What makes it messy |
|---|---|---|
| Design registry | ~21k design submissions: designer, rationale, inspiration, series | 846 submissions are the same molecule proposed again |
| CRO orders | ~110 order sheets | ~40 different column layouts; old and new ID formats mixed |
| CRO shipments | ~600 shipment sheets | Vendor catalog numbers, salt forms, kekulized SMILES, some sheets carry no internal ID |
| Assay data | Biochemical assay DB + CDD Vault antiviral export | `99` stands in for "inactive"; `> 10.0`; `(IC50 could not be calculated)`; batches |

## How they get integrated

1. **Identity resolution** (`bioont/resolve.py`): RDKit standardization → strip salts → neutralize → parent InChIKey. Every record matches on structure first and falls back to its ID.
2. **Conflict detection**: when a record's ID points to compound A but its structure points to B, it goes into `data_issue`, split into stereo mismatch (341) vs real conflict (90).
3. **Value normalization**: qualifiers (`= < > n.c.`) are split out, units unified to µM, and the source text kept in `raw_value`.
4. **Ontology** (`bioont/schema.sql`): `compound / identifier / design / order_event / shipment_event / measurement / data_issue`

3,159 compounds turn out to appear under four or more names across the four systems.

## The cockpit

Two front ends over the same database. The static one (`web/`) is the fuller of the two.

- **Program overview** — series vs TPP, and the compounds that need work, ranked
- **SAR progress** — potency and ADME-adjacent properties over time, per series, with leads marked
- **Task queue** — directions dispatched to the team that can act on them
- **Compound 360** — search by any name from any system → structure, every alias, design hypothesis, timeline, all assay data, full optimization list
- **Progress tracker** — replay the program on any date: what's in transit, what's stuck, cycle time per vendor
- **Integration & data quality** — alignment rates and every issue found

### Lead triage and optimization directions

Compounds are bucketed **Lead** (3/3 TPP), **Backup** (Mpro met, antiviral ≤ 5 µM) and **待测抗病毒** (Mpro met, no cell data yet). A 15-rule engine then works out what is limiting each one, ranked by urgency, and every rule states its evidence and a concrete action:

- selectivity (trypsin counter-screen), safety window, cytotoxicity
- enzyme-to-cell drop, cell potency, metabolic risk (cLogP)
- molecular size, ligand efficiency (LE / LipE), physchem (TPSA, rotatable bonds), warhead reactivity
- data gaps, kept separate so a missing measurement never reads as a pass

Two numbers are computed conservatively on purpose: **CC50 takes the worst cell line**, not the friendliest, and the **safety window pairs CC50 and EC50 within the same cell line**. On one compound the naive cross-assay ratio reads 120× where the matched pair reads 4×.

### Task layer

Tasks are not typed in — they are accepted from the directions the rules already produced, so the project lead confirms rather than describes. Each axis routes to a team (chemistry / biology / virology / DMPK), dispatch works per row, per direction or in bulk over a filter, and **a task closes when its data comes back**, not when someone clicks done: the rules re-run, and the compound's next direction takes its place. If the returned number doesn't fix the problem, the task still closes and says so.

Tasks live in browser localStorage — one browser, one viewer. Shared use needs a backend.

## Running it

```bash
pip install -r requirements.txt
bash scripts/fetch_data.sh        # clone Moonshot data into data/moonshot
python build_db.py                # ~1 min, writes data/ontology.db

python -m http.server -d web      # static cockpit at localhost:8000
streamlit run app/app.py          # or the Streamlit version
```

`web/data.json` is committed so the static cockpit runs without the pipeline; regenerate it with `python web/export_web.py`.

Tests for identity resolution and value parsing: `python -m unittest discover tests`.

## Known limits

- **No measured ADME.** Moonshot's public data has none — the solubility columns are empty, and the manuscript repo has no DMPK either. The ADME panel uses computed properties and says so; swap in real solubility / microsomal stability / permeability once a company ADME system is connected.
- **Assay dates are shipment dates.** The source has no test date, so time axes use arrival, which runs a week or two early.
- **TPP is invented** for the demo (Mpro IC50 ≤ 0.1 µM, antiviral EC50 ≤ 1 µM, CC50 ≥ 20 µM). Edit `TPP` at the top of `web/index.html`.
- The static cockpit covers the 3,969 compounds with an order, shipment or measurement, not the ~16k design-only ones.

## Next steps

- [ ] Natural-language Q&A: wrap the ontology as MCP tools ("Why was this series stopped?", "Generate this week's update")
- [ ] Open Source Malaria: meeting notes / GitHub issues → LLM extraction of decision records
- [ ] Postgres + RDKit cartridge in place of SQLite; a backend for shared tasks
