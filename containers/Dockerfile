FROM python:3.12-slim
ARG SRA_TOOLS_VERSION=3.1.1
RUN apt-get update && apt-get install -y --no-install-recommends curl ca-certificates pigz gzip \
    && curl -fsSL "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/${SRA_TOOLS_VERSION}/sratoolkit.${SRA_TOOLS_VERSION}-ubuntu64.tar.gz" | tar -xz -C /opt \
    && ln -s /opt/sratoolkit.${SRA_TOOLS_VERSION}-ubuntu64/bin/prefetch /usr/local/bin/prefetch \
    && ln -s /opt/sratoolkit.${SRA_TOOLS_VERSION}-ubuntu64/bin/fasterq-dump /usr/local/bin/fasterq-dump \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/pipeline
COPY pyproject.toml requirements.txt ./
COPY modules ./modules
COPY pipeline.py config.yaml ./
COPY profiles ./profiles
RUN pip install --no-cache-dir -r requirements.txt && pip install --no-cache-dir --no-deps .
# Runtime output goes to a mounted volume, never into the image:  docker run -v /big/disk/out:/output ...
ENV PIPELINE_OUTPUT_DIR=/output
VOLUME /output
ENTRYPOINT ["python", "/opt/pipeline/pipeline.py"]
