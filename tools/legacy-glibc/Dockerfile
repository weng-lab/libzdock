# Copyright (c) 2019-2026 Arjan van der Velde, Weng Lab
# SPDX-License-Identifier: BSD-2-Clause

# A C++ toolchain on glibc 2.39, the newest glibc whose scanf reads malformed
# numbers as Ubuntu 14.04's 2.19 does (rust/src/cscan.rs): the reference the
# Rust port's differential tests compare against on hosts with a newer glibc.
FROM ubuntu:24.04
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ make \
    && rm -rf /var/lib/apt/lists/*
