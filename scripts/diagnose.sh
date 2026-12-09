#!/usr/bin/env bash
# Collect a short, pasteable summary of a Nextflow run for troubleshooting.
# Run from the project folder (where you ran qsub):   bash scripts/diagnose.sh
# Output is printed and also saved to diagnose_report.log (git-ignored).
# Nothing is modified; it only reads logs and lists folders.

cd "$(dirname "${BASH_SOURCE[0]}")/.." || exit 1
OUT=diagnose_report.log
NFLOG=.nextflow.log
strip() { sed 's/\x1b\[[0-9;?]*[a-zA-Z]//g; s/\x1b(B//g' | tr -d '\r'; }

{
echo "=== diagnose $(date '+%F %T') on $(hostname) ==="
echo "project: $PWD"
echo "git:     $(git log --oneline -1 2>/dev/null || echo 'not a git repo')  $(git status --short 2>/dev/null | wc -l) uncommitted file(s)"
echo "params:  gtotree_hmm_dir in config? $(grep -c gtotree_hmm_dir nextflow.config main.nf 2>/dev/null | tr '\n' ' ')"

echo; echo "=== inputs / setup state ==="
printf 'genomes/*.fasta:            %s\n' "$(ls genomes/*.fasta 2>/dev/null | wc -l)"
printf 'relatives/selected/*.fna:   %s\n' "$(ls relatives/selected/*.fna 2>/dev/null | wc -l)"
printf 'containers:                 %s\n' "$(ls containers/*.sif 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' ')"
printf 'bakta db:                   %s\n' "$(ls -d db/bakta/db-* 2>/dev/null | tr '\n' ' ')"
printf 'gtotree hmm dir contents:   %s\n' "$(ls db/gtotree_hmms 2>/dev/null | head -5 | tr '\n' ' ')"
printf 'results/:                   %s\n' "$(ls results 2>/dev/null | tr '\n' ' ')"
printf 'results/bakta (queries):    %s\n' "$(ls results/bakta 2>/dev/null | wc -l)"
printf 'results/bakta_relatives:    %s\n' "$(ls results/bakta_relatives 2>/dev/null | wc -l)"
printf 'results/trees:              %s\n' "$(ls results/trees 2>/dev/null | tr '\n' ' ')"

echo; echo "=== PBS jobs ==="
if command -v qstat >/dev/null 2>&1; then qstat -u "$USER" 2>&1 | head -15; else echo "qstat not found"; fi

echo; echo "=== Nextflow run ==="
if [[ -f $NFLOG ]]; then
  grep -m1 -E "Launching|Run name|Session ID" $NFLOG | strip | cut -c1-200
  grep -E "Pipeline completed|Execution cancelled|Execution complete" $NFLOG | tail -2 | strip | cut -c1-200
  echo "-- tasks per status (from .nextflow.log) --"
  for s in COMPLETED FAILED ABORTED; do
    printf '%s: %s\n' "$s" "$(grep -c "status: $s" $NFLOG)"
  done
else
  echo "no $NFLOG here (run this from the folder you launched in)"
fi

echo; echo "=== failed tasks (last 3 distinct) ==="
if [[ -f $NFLOG ]]; then
  mapfile -t DIRS < <(grep -A1 "^Work dir:\|Work dir:$" $NFLOG 2>/dev/null | strip \
      | grep -oE '/[^ ]*/work/[0-9a-f]{2}/[0-9a-f]{6,}[^ ]*' | awk '!seen[$0]++' | tail -3)
  # fallback: any work dir with a non-zero exit code
  if [[ ${#DIRS[@]} -eq 0 && -d work ]]; then
    mapfile -t DIRS < <(find work -maxdepth 3 -name .exitcode -newer "$NFLOG" 2>/dev/null \
        | while read -r f; do [[ "$(cat "$f")" != 0 ]] && dirname "$f"; done | tail -3)
  fi
  if [[ ${#DIRS[@]} -eq 0 ]]; then echo "none found"; fi
  for d in "${DIRS[@]}"; do
    echo; echo "--- $d"
    echo "exit code: $(cat "$d/.exitcode" 2>/dev/null || echo '?')"
    echo "command (first lines of .command.sh):"; { head -4 "$d/.command.sh"; echo "   [...]"; tail -12 "$d/.command.sh"; } 2>/dev/null | cut -c1-160
    echo "-- .command.err (last 25, progress bars removed) --"; tr '\r' '\n' < "$d/.command.err" 2>/dev/null | strip | grep -v 'it/s\]' | tail -25 | cut -c1-220
    echo "-- files in task dir --"; ls "$d" 2>/dev/null | head -20 | tr '\n' ' '; echo
    echo "-- .command.out (last 25) --"; tail -25 "$d/.command.out" 2>/dev/null | strip | cut -c1-220
  done
fi

echo; echo "=== last error block in PBS log ==="
LOG=$(ls -t *.log 2>/dev/null | grep -v diagnose_report | head -1)
if [[ -n $LOG ]]; then
  echo "($LOG)"
  strip < "$LOG" | tr '\r' '\n' | grep -v 'it/s\]' > /tmp/diag_pbs.$$
  n=$(grep -n 'ERROR ~' /tmp/diag_pbs.$$ | tail -1 | cut -d: -f1)
  if [[ -n $n ]]; then sed -n "${n},$((n+30))p" /tmp/diag_pbs.$$ | cut -c1-220; else tail -15 /tmp/diag_pbs.$$ | cut -c1-200; fi
  rm -f /tmp/diag_pbs.$$
fi
} 2>&1 | tee "$OUT"

echo; echo "Saved to $OUT. Paste its contents (or the file) into the chat."
