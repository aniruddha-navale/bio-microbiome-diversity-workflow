FROM python:3.11-slim

WORKDIR /workflow

# Install the package and workflow dependencies first, for better layer caching.
COPY pyproject.toml README.md ./
COPY src ./src
RUN pip install --no-cache-dir ".[workflow,test]"

COPY config ./config
COPY workflow ./workflow
COPY tests ./tests

# Results are written to /workflow/results; mount a volume there to keep them.
CMD ["snakemake", "--cores", "2", "-s", "workflow/Snakefile"]
