#!/bin/bash
#==============================
# Pipeline nf-core/nanostring
#==============================

# Cargar Nextflow
# conda activate nextflow-env

# Variables
PIPELINE_DIR="/media/ibp10685/espacio_simulaci/nanostring/nf-core-nanostring_1.3.3/1_3_3"
SINGULARITY_CACHE="/media/ibp10685/espacio_simulaci/nanostring/singularity-images"
OUTDIR="/media/ibp10685/espacio_simulaci/nanostring/results"
SAMPLESHEET="/media/ibp10685/espacio_simulaci/nanostring/samplesheet.csv"

# Crear carpeta de resultados
mkdir -p $OUTDIR
mkdir -p $SINGULARITY_CACHE

# Definir variable de entorno para Singularity
export NXF_SINGULARITY_CACHEDIR=$SINGULARITY_CACHE

# Ejecutar pipeline
nextflow run $PIPELINE_DIR \
    -profile singularity \
    --outdir $OUTDIR \
    --input $SAMPLESHEET \
    -resume \
    -with-trace \
    -with-timeline \
    -with-report


