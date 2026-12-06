FROM python:3.10-slim-bookworm@sha256:5be5aaecb962a41567bc8041f1e9e3432cb085b037fe057f9a562630b2e4b370

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl hmmer prodigal samtools bedtools procps libgomp1 \
    && rm -rf /var/lib/apt/lists/* \
    && python -m pip install --no-cache-dir --only-binary=:all: \
        'biopython==1.81' 'numpy==1.23.3' 'scipy==1.13.1' 'pandas==2.2.2' \
        'scikit-learn==1.1.2' 'joblib==1.4.2' \
    && python -m pip install --no-cache-dir 'torch==1.11.0+cpu' --extra-index-url https://download.pytorch.org/whl/cpu \
    && curl -fsSL --retry 3 \
        https://raw.githubusercontent.com/LorMeBioAI/LorBin/ee10232282c2b71ed3ce2a34d5dbd78af3dd0b0a/dist/lorbin-0.1.0.tar.gz \
        -o /tmp/lorbin-0.1.0.tar.gz \
    && echo 'edb2e20b2042c2ab89c8663028352f5c9c5b5a392685b1bee3b8c85c8c89ecea  /tmp/lorbin-0.1.0.tar.gz' | sha256sum -c - \
    && python -m pip install --no-cache-dir --no-deps /tmp/lorbin-0.1.0.tar.gz \
    && rm /tmp/lorbin-0.1.0.tar.gz

COPY lorbin_compat.py /tmp/
RUN python /tmp/lorbin_compat.py && rm /tmp/lorbin_compat.py && LorBin --help >/dev/null
