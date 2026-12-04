# syntax=docker/dockerfile:experimental

FROM rocker/rstudio:4.6

ENV SETUPDIR=/usr/local/setup

COPY docker/setup_r2u.sh .

# NOTE: we remove system libs in /usr/lib from OpenMS (libc etc, all except libOpenMS*) that shouldn't be installed --> they conflict with RStudio
# NOTE: this should be updated when we upgrade OpenMS

RUN --mount=type=cache,id=cache_apt,target=/var/cache/apt --mount=type=cache,id=lib_apt,target=/var/lib/apt apt-get update -y && \
    apt-get install -y --no-install-recommends libssl-dev libssh2-1-dev wget libnode-dev openbabel \
        libxml2-dev libxslt1-dev openjdk-17-jdk libmagick++-dev pandoc git texinfo libfribidi-dev ghostscript \
        zlib1g-dev libxml2-dev libnetcdf-dev libglpk-dev tzdata libnetcdf-dev netcdf-bin ccache bzip2 xz-utils \
        python3-venv python3-pip python3-dev libqt6svg6 libqt6network6 libsvm3 libxerces-c3.2t64 libsnappy1v5 && \
    mkdir -p $SETUPDIR && \
    wget -P $SETUPDIR https://github.com/OpenMS/OpenMS/releases/download/v3.6.0/OpenMS-3.6.0-Debian-Linux-x86_64.deb && \
    dpkg --ignore-depends libqt6gui6t64,libqt6opengl6t64,libqt6openglwidgets6t64,libqt6widgets6t64 -i $SETUPDIR/OpenMS-3.6.0-Debian-Linux-x86_64.deb && \
    rm -rf $SETUPDIR && \
    find /usr/lib -maxdepth 1 -type f ! -name 'libO*' ! -name 'libth*' ! -name 'libC*' ! -name 'libicu*' ! -name 'libboost_regex*' -print0 | xargs -0 rm && \
    apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/* && \
    echo 'PATH=/home/rstudio/bin:${PATH}' >> /usr/local/lib/R/etc/Renviron && R CMD javareconf && \
    bash ./setup_r2u.sh && rm -rf ./setup_r2u.sh

USER rstudio
WORKDIR /home/rstudio

COPY --chown=rstudio docker/install_deps.R .
COPY --chown=rstudio docker/install_deps.sh .
COPY --chown=rstudio docker/rstudio/ccache.conf /home/rstudio/.ccache/
COPY --chown=rstudio docker/rstudio/Makevars /home/rstudio/.R/

ENV R_REMOTES_NO_ERRORS_FROM_WARNINGS=true OPENMS_DATA_PATH=/usr/share/OpenMS _R_CHECK_FORCE_SUGGESTS_=0 R_MAX_NUM_DLLS=250

RUN  echo 'options(java.parameters = "-Djava.awt.headless=true")' >> .Rprofile && \
     echo 'options(pkg.build_extra_flags = FALSE)' >> .Rprofile

ARG GIT_BRANCH=master
ENV GIT_BRANCH=${GIT_BRANCH}
RUN --mount=type=cache,id=ccache,target=/home/rstudio/ccache,uid=1000,gid=1000 Rscript install_deps.R && bash install_deps.sh && rm -f install_deps.R install_deps.sh DESCRIPTION

RUN Rscript -e 'remove.packages("patRoon")' && rm -rf /home/rstudio/.R/Makevars

CMD ["R"]
