set -euo pipefail
cd -- "$(dirname -- "$0")"
pid="$(cat ../independent/TL1A/generation.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
calibration="$(realpath ../../../runs/TL1A/esmfold2-calibration-20261120)"
python="/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python"
export PYTHONPATH="$calibration/biohub-esm" OMP_NUM_THREADS=4 HF_HUB_OFFLINE=1
export ESM_SEED=56 ESM_STATUS_FILE=status-56.json ESM_BRIDGE_PROFILE=paper_schedule
"$python" -u TL1A/predict.py "$calibration/weights-xet" >> TL1A/bridge-56.log 2>&1
"$python" -u review.py 56 TL1A >> review-56.log 2>&1
python3 - <<'PY'
import json
from pathlib import Path
w=Path('.')
first, second=[json.loads((w/f'decisions-seed{s}.json').read_text()) for s in (59,56)]
tl_first=next(row for row in first if row['target']=='TL1A')
tl_second=second[0]
assert tl_first['requires_second_seed']
final={'IL7RA':{'profile':'paper_schedule','basis':'seed 59 passed reference comparisons'},
       'TL1A':{'profile':'history','basis':'material protocol dependence on calibrated seeds; history preserves comparability',
               'report_sensitivity_under':'paper_schedule',
               'bridge_seed56_reasons':tl_second['reasons']},
       'official_match':'unverified','screen':61,'holdout':[62,63]}
(w/'profile-decisions.json').write_text(json.dumps(final,indent=2)+'\n')
PY
touch COMPLETE_56
