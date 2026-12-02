-- Ontology: the objects a project lead thinks in, not the tables each system happens to have.

CREATE TABLE compound (
  compound_id     INTEGER PRIMARY KEY,
  parent_inchikey TEXT UNIQUE NOT NULL,
  parent_smiles   TEXT,
  mw REAL, clogp REAL, tpsa REAL, hbd INTEGER, hba INTEGER
);

-- Every name a compound goes by, in every system
CREATE TABLE identifier (
  compound_id INTEGER REFERENCES compound,
  id_type     TEXT,   -- design_id, old_design_id, cdd_name, vendor_catalog, shipment_label
  id_value    TEXT,
  source      TEXT,
  UNIQUE (id_type, id_value, compound_id)
);
CREATE INDEX ix_identifier_value ON identifier (id_value);

-- A design idea: who proposed it and why (the "hypothesis" layer)
CREATE TABLE design (
  design_id   TEXT PRIMARY KEY,
  compound_id INTEGER REFERENCES compound,
  submission  TEXT,
  creator     TEXT,
  series      TEXT,
  rationale   TEXT,
  notes       TEXT,
  fragments   TEXT,
  inspired_by TEXT,
  covalent    INTEGER
);

CREATE TABLE order_event (
  compound_id INTEGER REFERENCES compound,
  raw_id TEXT, vendor TEXT, order_date TEXT, comment TEXT, source_file TEXT,
  resolved_by TEXT
);

CREATE TABLE shipment_event (
  compound_id INTEGER REFERENCES compound,
  raw_id TEXT, catalog_id TEXT, vendor TEXT, destination TEXT, ship_date TEXT,
  purity REAL, salt TEXT, source_file TEXT, resolved_by TEXT
);

CREATE TABLE measurement (
  compound_id   INTEGER REFERENCES compound,
  assay         TEXT,
  endpoint      TEXT,       -- IC50, EC50, CC50
  qualifier     TEXT,       -- =, <, >, n.c.
  value_um      REAL,       -- normalized to µM
  raw_value     TEXT,       -- exactly what the source system said
  batch         TEXT,
  source_system TEXT,
  resolved_by   TEXT
);

-- Records we could not place, and records whose ID and structure disagree
CREATE TABLE data_issue (
  source TEXT, raw_id TEXT, raw_smiles TEXT, issue TEXT, detail TEXT
);
