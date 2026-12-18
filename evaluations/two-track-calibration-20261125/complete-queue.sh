set -uo pipefail
cd -- "$(dirname -- "$0")"
pid="$(cat independent/IL7RA/generation.pid)"
while ps -p "$pid" -o stat= | grep -Eq '^[^Z]'; do sleep 5; done
python=/pyg-vepfs/public/qlw/nf-pipelines/tools/esmfold2/.venv/bin/python
for arm in TL1A-independent TL1A-interface IL7RA-independent; do
 printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$arm" started >> queue.tsv
 case "$arm" in
  TL1A-independent) "$python" -u independent/validate.py TL1A > independent/TL1A/validation-worker.log 2>&1 ;;
  TL1A-interface) (cd TL1A-interface && bash run.sh > worker.log 2>&1) ;;
  IL7RA-independent) "$python" -u independent/validate.py IL7RA > independent/IL7RA/validation-worker.log 2>&1 ;;
 esac
 code=$?
 printf '%s\t%s\t%s\n' "$(date -Iseconds)" "$arm" "$code" >> queue.tsv
done
touch QUEUE_EXITED
