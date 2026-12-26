FROM python:3.11-slim

LABEL org.opencontainers.image.title="MetaUQ" \
      org.opencontainers.image.description="Evidence-calibrated shotgun metagenomics calibration & uncertainty layer" \
      org.opencontainers.image.licenses="MIT"

# procps provides `ps`, required by Nextflow to collect container task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/metauq
COPY pyproject.toml README.md ./
COPY src ./src

RUN pip install --no-cache-dir . && \
    metaverity --help > /dev/null && \
    metauq --help > /dev/null

# No ENTRYPOINT so Nextflow can execute process scripts via /bin/bash
CMD ["metaverity", "--help"]
