FROM python:3.8-slim

ARG DEEPFRI_COMMIT=3bd6c7eae67894ccedbe1117e33b3abe544bca71

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONUNBUFFERED=1 \
    TF_CPP_MIN_LOG_LEVEL=2 \
    PYTHONPATH=/opt/DeepFRI:/workspace:/workspace/processing

RUN apt-get update \
    && apt-get install -y --no-install-recommends git libgomp1 openjdk-17-jre-headless \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt /tmp/requirements.txt
RUN pip install --no-cache-dir --upgrade pip \
    && pip install --no-cache-dir -r /tmp/requirements.txt

# DeepFRI code is pinned by commit; weights are mounted at /models, not baked in.
RUN git clone https://github.com/flatironinstitute/DeepFRI.git /opt/DeepFRI \
    && cd /opt/DeepFRI \
    && git checkout "${DEEPFRI_COMMIT}" \
    && rm -rf /opt/DeepFRI/.git

COPY entrypoint.sh /usr/local/bin/entrypoint.sh
# A Windows checkout can add CRLF; the shebang needs LF.
RUN sed -i 's/\r$//' /usr/local/bin/entrypoint.sh \
    && chmod +x /usr/local/bin/entrypoint.sh
ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]

WORKDIR /workspace
CMD ["python", "-m", "deepfri_infer", "--help"]
