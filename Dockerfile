FROM bioconductor/bioconductor_docker:RELEASE_3_24
#FROM bioconductor/bioconductor_docker:devel

# install base packages
RUN Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)){install.packages("BiocManager")}; \
    BiocManager::install(c("TxDb.Hsapiens.UCSC.hg38.knownGene", "TxDb.Hsapiens.UCSC.hg19.knownGene"))'
# GitHub packages are installed from archive URLs: remotes::install_github uses the
# GitHub API, whose anonymous rate limit fails builds on shared CI runners
RUN Rscript -e 'install.packages(c("optparse", "R.utils", "remotes")); \
    remotes::install_url("https://github.com/raerose01/deconstructSigs/archive/HEAD.tar.gz", \
        repos = BiocManager::repositories(), upgrade = "never")'
RUN Rscript -e 'BiocManager::install(c("GenomicRanges", "IRanges", "DNAcopy", "Biostrings", "GenomicFeatures", "rtracklayer",\
"S4Vectors", "rhdf5", "VariantAnnotation", "Rsamtools", "BiocGenerics"))'

# patched PSCBS with support of interval weights
RUN Rscript -e 'remotes::install_url("https://github.com/lima1/PSCBS/archive/add_dnacopy_weighting.tar.gz", \
        repos = BiocManager::repositories(), upgrade = "never")'

RUN apt update \
    && apt install -y --no-install-recommends apt-utils python-is-python3 \
    openjdk-17-jre-headless \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# tex support for building vignettes
# RUN apt update \
#     && apt install -y --no-install-recommends \
#     texlive \
#     texlive-latex-extra \
#     texlive-fonts-extra \
#     texlive-bibtex-extra \
#     texlive-science \
#     texi2html \
#     texinfo \
#     && apt-get clean \
#     && rm -rf /var/lib/apt/lists/*

# install GenomicsDB
ENV GENOMICSDB_PATH=/opt/GenomicsDB
# develop commit (2026-10-28): reads vidmap.json/callset.json numbers stored as strings,
# as written by GATK 4.5 and later (GenomicsDB >= 1.5); GenomicsDB main cannot
# (GenomicsDB/GenomicsDB#357, fixed by #363 and #372; PureCN #394)
ENV GENOMICSDB_COMMIT=924a23e0b27f0642a7a121b532034bb0e66812e3
RUN mkdir $GENOMICSDB_PATH
ENV INSTALL_PREFIX=$GENOMICSDB_PATH
ENV PREREQS_ENV=$GENOMICSDB_PATH/genomicsdb_prereqs.sh
#ARG TARGETPLATFORM
#RUN if [ "$TARGETPLATFORM" = "linux/amd64" ]; then JAVA_HOME="/usr/lib/jvm/java-17-openjdk-amd64"; else JAVA_HOME=/usr/lib/jvm/java-17-openjdk-arm64; fi
#ENV MAVEN_VERSION=3.9.5

WORKDIR /tmp

RUN git clone https://github.com/GenomicsDB/GenomicsDB.git && \
    cd GenomicsDB && git checkout $GENOMICSDB_COMMIT && \
    git submodule update --init --recursive && \
    cd scripts/prereqs && \
    ./install_prereqs.sh && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

# Workarounds for the CMake 4 / GCC 15 toolchain of Ubuntu 26.04 (Bioconductor >= 3.24):
# - CMAKE_POLICY_VERSION_MINIMUM: CMake 4 refuses bundled dependencies (aws-c-common
#   via TileDB) that declare cmake_minimum_required < 3.5
# - "-include cstdint" and the stdint.h patch of TileDB's OpenSSL shim (copied into the
#   GCS SDK, which does not see CXXFLAGS): the bundled AWS (1.8) and GCS C++ SDKs use
#   uint8_t etc. without including <cstdint>, which GCC >= 13 no longer pulls in transitively
RUN chmod +x $PREREQS_ENV && \
    $PREREQS_ENV && \
    sed -i '1i #include <stdint.h>' GenomicsDB/dependencies/TileDB/core/include/misc/tiledb_openssl_shim.h && \
    export CMAKE_POLICY_VERSION_MINIMUM=3.5 CXXFLAGS="-include cstdint" && \
    cmake -DCMAKE_INSTALL_PREFIX=$GENOMICSDB_PATH -DCMAKE_BUILD_TYPE=Release -DDISABLE_TESTING=1 ./GenomicsDB && \
    make -j4 && make install && \
    rm -rf /tmp/GenomicsDB
  
# install GenomicsDB R bindings
RUN Rscript -e 'remotes::install_url("https://github.com/nalinigans/GenomicsDB-R/archive/master.tar.gz", \
        configure.args = "--with-genomicsdb=/opt/GenomicsDB/", repos = BiocManager::repositories(), upgrade = "never")'

# install PureCN from the GitHub release branch (a branch, tag or commit of lima1/PureCN)
# to get release bug fixes before Bioconductor builds them
ARG PURECN_REF=backport-3.24-399-394
RUN Rscript -e 'remotes::install_url(paste0("https://github.com/lima1/PureCN/archive/", Sys.getenv("PURECN_REF"), ".tar.gz"), \
        dependencies = TRUE, repos = BiocManager::repositories(), upgrade = "never")'
#RUN Rscript -e 'BiocManager::install("PureCN", dependencies = TRUE)'
ENV PURECN=/usr/local/lib/R/site-library/PureCN/extdata

# add symbolic link and paths
ENV PATH=$GENOMICSDB_PATH/bin:$PATH
WORKDIR /opt
RUN ln -s $PURECN /opt/PureCN

# install GATK4
ENV GATK_VERSION="4.7.0.0"
RUN wget --no-verbose https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip && \
    unzip gatk-${GATK_VERSION}.zip -d /opt && \
    rm gatk-${GATK_VERSION}.zip

ENV PATH=/opt/gatk-${GATK_VERSION}:$PATH

# GATK requires Java 17; the base image's default-jdk (Ubuntu 26.04) is Java 25
RUN update-alternatives --set java "$(ls -d /usr/lib/jvm/java-17-openjdk-*)/bin/java" && \
    java -version 2>&1 | grep -q 'version "17' 

CMD ["/bin/bash"]
