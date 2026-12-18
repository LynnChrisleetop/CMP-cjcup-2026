#!/bin/bash
set -euo pipefail
p=/pyg-vepfs/public/qlw/bohrium-competitions-20261116/opt/cjcup-toolkit-v14/modern-reuse-env/bin/python
"$p" -Bu plan.py > initial-preflight.log 2>&1
cp input-preflight.json input-preflight-before-cb.json
"$p" -Bu augment-input.py > atom-repair.log 2>&1
sed -i "s/'D':10,'A':219/'D':10,'A':219/" verify-cb.py
"$p" -Bu verify-cb.py > verified-input.log 2>&1
sha256sum *.py *.sh design.json generation-inputs.json input-preflight.json cb-verified-preflight.json distinct83-cb.pdb cb-repair-proof.json > INPUT-SHA256SUMS
sha256sum --quiet -c INPUT-SHA256SUMS
