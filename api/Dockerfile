# PPD-20 API image. Based on the PPD-10 DeepFRI runtime so upload inference
# works inside the same container as the REST endpoints.
FROM python:3.11-slim

ARG DEEPFRI_COMMIT=3bd6c7eae67894ccedbe1117e33b3abe544bca71

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    TF_CPP_MIN_LOG_LEVEL=2 \
    PYTHONPATH=/opt/DeepFRI:/workspace:/workspace/processing

RUN apt-get update \
    && apt-get install -y --no-install-recommends git libgomp1 \
    && rm -rf /var/lib/apt/lists/*

COPY api/requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -r /tmp/requirements.txt

# DeepFRI code is pinned by commit; weights are mounted at /models, not baked in.
RUN git clone https://github.com/flatironinstitute/DeepFRI.git /opt/DeepFRI \
    && cd /opt/DeepFRI \
    && git checkout "${DEEPFRI_COMMIT}" \
    && rm -rf /opt/DeepFRI/.git

COPY api /workspace/api
COPY processing /workspace/processing
COPY graph /workspace/graph
COPY therapeutics /workspace/therapeutics

WORKDIR /workspace
EXPOSE 8000
CMD ["uvicorn", "api.main:app", "--host", "0.0.0.0", "--port", "8000"]
