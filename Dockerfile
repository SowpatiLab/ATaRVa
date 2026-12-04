FROM python:3.12-slim-bookworm AS builder

# Parasail's source build (used on ARM64) needs GNU autotools as well as a compiler.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        autoconf \
        automake \
        build-essential \
        libbz2-dev \
        libcurl4-openssl-dev \
        liblzma-dev \
        libssl-dev \
        libtool \
        m4 \
        pkg-config \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

RUN python -m venv /opt/venv
ENV PATH="/opt/venv/bin:${PATH}"

WORKDIR /build
COPY pyproject.toml README.md LICENSE LICENSE-SSW ./
COPY ATARVA/ ./ATARVA/
RUN python -m pip install --no-cache-dir .


FROM python:3.12-slim-bookworm AS runtime

RUN apt-get update \
    && apt-get install -y --no-install-recommends libcurl4 libgomp1 libssw0 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /opt/venv /opt/venv
ENV PATH="/opt/venv/bin:${PATH}" \
    PYTHONUNBUFFERED=1

# The repository's Linux SSW binary is x86-64. Use the native Debian library
# on every architecture, at the location expected by ATARVA.ssw_lib.
RUN set -eu; \
    ssw_library="$(dpkg-query -L libssw0 | sed -n '/\/libssw\.so\.0$/p')"; \
    test -n "$ssw_library"; \
    package_dir="$(python -c 'import ATARVA; from pathlib import Path; print(Path(ATARVA.__file__).parent)')"; \
    ln -sf "$ssw_library" "$package_dir/libssw.so"

# Check the installed entry point and exercise the native alignment library.
WORKDIR /data
RUN python -m pip check \
    && atarva --help \
    && atarva genotype --help \
    && atarva merge --help \
    && python -c "import parasail; matrix = parasail.matrix_create('ACGT', 2, -2); assert parasail.nw_trace('ACGT' * 10, 'ACGT' * 10, 3, 1, matrix).score == 80" \
    && python -c "from ATARVA.realignment import Inputs, stripSW; assert stripSW(Inputs('ACGT' * 10, 'ACGT' * 10), False)[0] == 80"

ENTRYPOINT ["atarva"]
CMD ["--help"]
