# Cell Ranger 11.0.0, built from the 10x Genomics binary tarball, which is not part of this
# repository: download cellranger-11.0.0.tar.xz from 10x Genomics (accepting their licence) into
# this directory first. Do not publish the resulting image, see README "Cell Ranger versions".
#
#   docker build -t cellranger:11.0.0 docker/cellranger
#
# Cell Ranger lives under /opt, not under a directory a cluster bind mounts over the image (e.g.
# /software on CBE).
FROM debian:trixie-slim

ENV DEBIAN_FRONTEND=noninteractive \
    TZ=UTC \
    LANG=C.UTF-8

# procps: Nextflow needs `ps`; the rest are runtime basics of the cellranger wrappers
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        procps ca-certificates curl less xz-utils \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# ADD extracts a local tar.xz -> /opt/cellranger-11.0.0
ADD cellranger-11.0.0.tar.xz /opt/
ENV PATH=/opt/cellranger-11.0.0:${PATH}

RUN cellranger --version

LABEL version="11.0.0"
LABEL description="10x Genomics Cell Ranger 11.0.0"
