# The originals that mr_fast reproduces, pinned. See docs/ORIGINALS.md.
# R 4.3.3 of Ubuntu 24.04 with the reference BLAS and LAPACK (no OpenBLAS in the image).
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
      r-base-core r-base-dev plink1.9 python3 ca-certificates git libcurl4-openssl-dev libssl-dev \
      r-cran-ggplot2 r-cran-dplyr r-cran-glmnet r-cran-data.table r-cran-cowplot \
      r-cran-gridextra r-cran-jsonlite r-cran-knitr r-cran-lattice r-cran-magrittr \
      r-cran-mass r-cran-pbapply r-cran-psych r-cran-rmarkdown r-cran-tidyr r-cran-cli \
      r-cran-httr r-cran-remotes r-cran-plyr r-cran-rlang r-cran-stringr r-cran-tibble \
      r-cran-curl r-cran-rcpp r-cran-rcpparmadillo \
    && rm -rf /var/lib/apt/lists/*
RUN Rscript -e 'options(repos = "https://cloud.r-project.org"); \
      remotes::install_github(c( \
        "rondolab/MR-PRESSO@3e3c92d7eda6dce0d1d66077373ec0f7ff4f7e87", \
        "MRCIEU/ieugwasr@ce5d0c07c40f1f9cdafff40bb6a644a3913c9ad6", \
        "WSpiller/RadialMR@c9f3a5277f4a89779de01f881d97d92fd51a6f10", \
        "MRCIEU/TwoSampleMR@c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6"), upgrade = "never")'
CMD ["R"]
