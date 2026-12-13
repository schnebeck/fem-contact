#!/bin/sh
# fem-contact - scripts/compare-ccx.sh
# Runs CalculiX on the example decks in a throwaway container and compares fem-contact with it.
#
# Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
# Generator: Claude Opus 5.5
#
# SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
# SPDX-License-Identifier: GPL-3.0-or-later
#
# Needs docker and network access for the Debian package calculix-ccx.
# The .dat files CalculiX writes go to a temporary directory; the test
# tests/ccx.rs then compares every table with the tables fem-contact
# computes and prints the largest relative difference per deck. The
# tables in tests/data stay as they are. CARGO names another cargo
# command, for instance one that runs in a container.

set -eu

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp examples/cantilever.inp examples/layers.inp "$work"/
owner="$(id -u):$(id -g)"
timeout 1800 docker run --rm --init -v "$work":/w -w /w debian:bookworm sh -c "
    apt-get update -qq &&
    apt-get install -y -qq calculix-ccx >/dev/null 2>&1 &&
    ccx -v | head -2 &&
    for job in cantilever layers; do timeout 600 ccx -i \$job >\$job.log 2>&1; done;
    chown -R $owner /w"
FEM_CONTACT_CCX_DIR="$work" timeout 1800 ${CARGO:-cargo} test --release --test ccx -- --nocapture
