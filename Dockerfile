# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

# Test image: builds the native tools, installs the zdock Python package, and
# runs every test suite (C++, Python, Rust with the differential fuzz test).
#
#   git submodule update --init
#   docker build -t libzdock-test .
#   docker run --rm libzdock-test

FROM ghcr.io/astral-sh/uv:0.13.7 AS uv

FROM ubuntu:26.04
RUN apt-get update \
  && apt-get install -y --no-install-recommends \
     ca-certificates curl g++ git make python3 python3-venv \
  && rm -rf /var/lib/apt/lists/*
COPY --from=uv /uv /usr/local/bin/

RUN useradd --create-home tester && install -d -o tester /libzdock
USER tester
ENV PATH=/home/tester/.cargo/bin:/libzdock/python/.venv/bin:$PATH
WORKDIR /libzdock

# the Rust toolchain the crate pins
COPY --chown=tester rust/rust-toolchain.toml rust/
RUN curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs \
    | sh -s -- -y --profile minimal --component clippy --component rustfmt \
       --default-toolchain "$(sed -n 's/^channel = "\(.*\)"/\1/p' rust/rust-toolchain.toml)"

# the Python tools, then the package itself
COPY --chown=tester python/pyproject.toml python/uv.lock python/README.md python/LICENSE python/
RUN uv --directory python sync --locked --no-install-project

COPY --chown=tester . .
RUN uv --directory python sync --locked \
  && make -j"$(nproc)" all test/test \
  && cd rust && cargo test --locked --no-run

CMD ["tools/test-all.sh"]
