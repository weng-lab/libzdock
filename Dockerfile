# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

# Test image: builds the native tools, installs the zdock Python package, and
# runs every test suite (C++ and Python).
#
#   git submodule update --init
#   docker build -t libzdock-test .
#   docker run --rm libzdock-test

FROM ghcr.io/astral-sh/uv:0.13.7 AS uv

FROM ubuntu:26.04
RUN apt-get update \
  && apt-get install -y --no-install-recommends \
     ca-certificates g++ git make python3 python3-venv \
  && rm -rf /var/lib/apt/lists/*
COPY --from=uv /uv /usr/local/bin/

RUN useradd --create-home tester && install -d -o tester /libzdock
USER tester
ENV PATH=/libzdock/python/.venv/bin:$PATH
WORKDIR /libzdock

# the Python tools, then the package itself
COPY --chown=tester python/pyproject.toml python/uv.lock python/README.md python/LICENSE python/
RUN uv --directory python sync --locked --no-install-project

COPY --chown=tester . .
RUN uv --directory python sync --locked \
  && make -j"$(nproc)" all test/test

CMD ["tools/test-all.sh"]
