"""PPD-11: batch DeepFRI inference with PySpark ``mapInPandas``.

Importing this package does not import TensorFlow or Spark. The model code is
loaded only inside the Spark workers, through ``deepfri_infer.predictor``.

    from deepfri_batch.job import JobSettings, run

    run(JobSettings(dataset_version="v1.0-demo100"))
"""

__all__ = ["JobSettings", "run"]

from .job import JobSettings, run  # noqa: E402,F401
