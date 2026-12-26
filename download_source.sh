#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

COMMIT="27ec26872d043da893ba16892b6a6d97b057161e"
BASE="https://raw.githubusercontent.com/IEAWindSystems/IEA-15-240-RWT/${COMMIT}"

mkdir -p source

curl --fail --location --retry 3 \
    "${BASE}/WT_Ontology/IEA-15-240-RWT.yaml" \
    -o source/IEA-15-240-RWT.yaml

curl --fail --location --retry 3 \
    "${BASE}/LICENSE" \
    -o source/LICENSE

cat > source/SHA256SUMS <<'SUMS'
af51499e4d4b35293f9c6bca7701a9af6df0b3884c532891b1cc133efd420978  IEA-15-240-RWT.yaml
SUMS

(cd source && sha256sum -c SHA256SUMS)

echo "Original WindIO dataset downloaded and verified."
