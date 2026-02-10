FROM python:3.11-slim

# Install FSL BET dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget \
    ca-certificates \
    libgl1 \
    libglib2.0-0 \
    dc \
    && rm -rf /var/lib/apt/lists/*

# Install FSL (minimal - just BET)
ENV FSLDIR=/usr/local/fsl
ENV FSLOUTPUTTYPE=NIFTI
ENV PATH="${FSLDIR}/bin:${PATH}"
RUN wget -q https://fsl.fmrib.ox.ac.uk/fsldownloads/fslconda/releases/fslinstaller.py -O /tmp/fslinstaller.py \
    && python /tmp/fslinstaller.py -d ${FSLDIR} --miniconda -V 6.0.7 \
    || echo "FSL install script finished" \
    && rm -f /tmp/fslinstaller.py

# Install the Python package
WORKDIR /app
COPY pyproject.toml .
COPY ct_perfusion/ ct_perfusion/
COPY template/ template/
COPY atlas/ atlas/
RUN pip install --no-cache-dir .

# XNAT mounts input to /input and expects output at /output
RUN mkdir -p /input /output

ENTRYPOINT ["ct-perfusion"]
