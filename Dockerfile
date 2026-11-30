# R 4.5.2 with Bioconductor 3.21. MeLSI needs R >= 4.5 and the scripts use the
# Bioconductor package microbiome. A fixed tag (not :latest) keeps builds the same.
FROM bioconductor/bioconductor_docker:RELEASE_3_21-r-4.5.2

# MeLSI 1.1.7 commit on GitHub
ARG MELSI_REF=19902ee27e
ENV MELSI_REF=${MELSI_REF}

WORKDIR /app

# Install the R packages before copying the code, so this slow layer is cached
# and only rebuilt when install_packages.R changes
COPY install_packages.R .
RUN Rscript install_packages.R

# Now copy the simulation scripts
COPY . .
RUN chmod +x run_sim.sh

# Default: run Table 1 simulation 1. Kubernetes Jobs override this and pass
# the table name, with JOB_COMPLETION_INDEX picking the simulation.
CMD ["./run_sim.sh", "table1", "1"]
