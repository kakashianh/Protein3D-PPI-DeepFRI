"""Fixed schema for the residue-level table produced by PPD-7."""

from __future__ import annotations

import pandas as pd

# column name -> pandas dtype
RESIDUE_FIELDS: tuple[tuple[str, str], ...] = (
    ("uniprot_id", "string"),
    ("source", "string"),
    ("source_id", "string"),
    ("chain_id", "string"),
    ("residue_index", "int32"),
    ("residue_name", "string"),
    ("residue_one_letter", "string"),
    ("ca_x", "float64"),
    ("ca_y", "float64"),
    ("ca_z", "float64"),
    ("b_factor", "float64"),
    ("plddt", "float64"),
    ("is_missing_ca", "bool"),
    ("sequence_mismatch", "bool"),
)

RESIDUE_COLUMNS: tuple[str, ...] = tuple(name for name, _ in RESIDUE_FIELDS)

PARTITION_COLUMNS: tuple[str, ...] = ("source", "uniprot_id_prefix")


def empty_frame() -> pd.DataFrame:
    """Return a DataFrame with every output column and the right dtype."""

    return pd.DataFrame({name: pd.Series(dtype=dtype) for name, dtype in RESIDUE_FIELDS})


def cast_frame(frame: pd.DataFrame) -> pd.DataFrame:
    """Drop unknown columns and cast the rest to the fixed schema."""

    out = frame.copy()
    for name, dtype in RESIDUE_FIELDS:
        if name not in out.columns:
            out[name] = pd.Series([None] * len(out), dtype=dtype)
            continue
        if dtype == "bool":
            out[name] = out[name].fillna(False).astype(bool)
        elif dtype == "int32":
            out[name] = out[name].astype("int32")
        else:
            out[name] = out[name].astype(dtype)
    return out[list(RESIDUE_COLUMNS)]


def spark_schema():
    """Return the PySpark ``StructType`` that matches ``RESIDUE_COLUMNS``."""

    from pyspark.sql.types import (
        BooleanType,
        DoubleType,
        IntegerType,
        StringType,
        StructField,
        StructType,
    )

    mapping = {
        "string": StringType(),
        "int32": IntegerType(),
        "float64": DoubleType(),
        "bool": BooleanType(),
    }
    return StructType(
        [StructField(name, mapping[dtype], True) for name, dtype in RESIDUE_FIELDS]
    )


def record_schema():
    """Schema of the record rows read from ``protein_records``."""

    from pyspark.sql.types import (
        IntegerType,
        StringType,
        StructField,
        StructType,
    )

    return StructType(
        [
            StructField("uniprot_id", StringType(), False),
            StructField("source", StringType(), True),
            StructField("source_id", StringType(), True),
            StructField("file_path", StringType(), False),
            StructField("protein_length", IntegerType(), True),
        ]
    )
