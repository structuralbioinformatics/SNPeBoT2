#!/bin/sh

echo "[INFO] Setting up environment..."

if [ -n "${CONDA_PREFIX:-}" ]; then
    echo "[INFO] Using active conda environment: $CONDA_PREFIX"
elif command -v module >/dev/null 2>&1; then
    echo "[INFO] Detected module system → loading HPC modules"

    module purge

    module load Python/3.12.3-GCCcore-13.3.0
    module load ClustalW2/2.1-GCC-13.3.0
    module load Clustal-Omega/1.2.4
    module load EMBOSS/6.6.0-GCC-13.3.0
    module load Modeller
    module load MEME/5.5.7
    module load BLAST+/2.16.0+
    module load HMMER/3.4
    #module load x3dna/2.5.0
    module load CD-HIT/4.8.1-GCC-13.3.0
    module load Ghostscript/10.03.1-GCCcore-13.3.0
else
    echo "[INFO] Using tools from PATH"
fi

