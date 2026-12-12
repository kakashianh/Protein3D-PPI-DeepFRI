FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /app

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY config.yaml ./
COPY migrations ./migrations
COPY structure_crawler ./structure_crawler
COPY annotation_crawler ./annotation_crawler

RUN useradd --create-home --uid 10001 crawler \
    && mkdir -p /data \
    && chown -R crawler:crawler /app /data

USER crawler

ENTRYPOINT ["python", "-m", "structure_crawler"]
CMD ["--help"]
