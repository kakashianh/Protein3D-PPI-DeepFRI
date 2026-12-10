CREATE TABLE IF NOT EXISTS protein_records (
    uniprot_id      text PRIMARY KEY,
    source          text,
    source_id       text,
    source_version  text,
    file_path       text,
    file_sha256     text,
    status          text NOT NULL DEFAULT 'pending'
                    CHECK (status IN ('pending', 'downloaded', 'failed', 'skipped')),
    attempts        integer NOT NULL DEFAULT 0,
    error           text,
    downloaded_at   timestamptz,
    updated_at      timestamptz NOT NULL DEFAULT now()
);

CREATE INDEX IF NOT EXISTS idx_protein_records_status ON protein_records (status);
CREATE INDEX IF NOT EXISTS idx_protein_records_source ON protein_records (source);
