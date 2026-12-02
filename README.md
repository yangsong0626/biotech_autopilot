# Biotech Ontology Demo — "Palantir for biotech", project-lead view

Takes one real drug discovery program's data, splits it into four separate "enterprise systems", then pulls them back together into one ontology. On top of that sits a cockpit for a project lead (PL).

Data: [COVID Moonshot](https://github.com/postera-ai/COVID_moonshot_submissions), an open-science SARS-CoV-2 Mpro inhibitor program (MIT license). Its data is messy in the same ways a company's internal data is, so nothing had to be faked.

## The four source systems

| System | Content | What makes it messy |
|---|---|---|
| Design registry | ~21k design submissions: designer, rationale, inspiration source, series | 846 submissions are the same molecule proposed again |
| CRO orders | ~110 order sheets | ~40 different column layouts; old and new ID formats mixed |
| CRO shipments | ~600 shipment sheets | Vendor catalog numbers, salt forms, kekulized SMILES, some sheets have no internal ID |
| Assay data | Biochemical assay DB + CDD Vault antiviral export | `99` stands in for "inactive"; `> 10.0`; `(IC50 could not be calculated)`; batches |

## How they get integrated

1. **Identity resolution** (`bioont/resolve.py`): RDKit standardization → strip salts → neutralize → parent InChIKey. Every record is matched on structure first and falls back to its ID if that fails.
2. **Conflict detection**: if a record's ID points to compound A but its structure points to B, the record goes into `data_issue`, split into stereo mismatch vs real conflict.
3. **Value normalization**: qualifiers (`= < > n.c.`) are split out, units are unified to µM, and the source text is kept in `raw_value`.
4. **Ontology** (`bioont/schema.sql`): `compound / identifier / design / order_event / shipment_event / measurement / data_issue`

## Cockpit (Streamlit)

- **Program overview**: series vs TPP, the compounds closest to candidate, monthly synthesis throughput
- **Compound 360**: search by any name from any system → structure, every alias, design hypothesis, timeline, all assay data
- **Progress tracker**: replay the program on any date; what's in transit, what's stuck, cycle time per vendor
- **Integration & data quality**: alignment rates, list of issues found

## Running it

```bash
pip install -r requirements.txt
bash scripts/fetch_data.sh        # clone Moonshot data into data/moonshot
python build_db.py                # about 1 minute, writes data/ontology.db
streamlit run app/app.py
```

## Next steps

- [ ] Natural-language Q&A: wrap the ontology as MCP tools ("Why was this series stopped?", "Generate this week's update")
- [ ] Open Source Malaria: meeting notes / GitHub issues → LLM extraction of decision records
- [ ] Hook up ChEMBL / AZ DMPK data to fill out the ADME columns
- [ ] Postgres + RDKit cartridge in place of SQLite
