FROM python:3.11-slim

LABEL org.opencontainers.image.title="MetaUQ" \
      org.opencontainers.image.description="Evidence-calibrated shotgun metagenomics calibration & uncertainty layer" \
      org.opencontainers.image.licenses="MIT"

WORKDIR /opt/metauq
COPY pyproject.toml README.md ./
COPY src ./src

RUN pip install --no-cache-dir . && \
    metauq --help > /dev/null

# No ENTRYPOINT so Nextflow can execute process scripts via /bin/bash
CMD ["metauq", "--help"]
