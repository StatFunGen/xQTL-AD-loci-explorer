#!/usr/bin/env bash
# usage: run_bench.sh <app_dir> <label> <port> <warm_reps> <cold_restarts> <outdir>
# Warm: one fresh R process, a throw-away first visit, then <warm_reps> new browser sessions.
# Cold: <cold_restarts> fresh R processes, first visit only (R start + data load + first session).
set -u; APP=$1; L=$2; PORT=$3; W=$4; C=$5; OUT=$6; mkdir -p "$OUT"
HERE=$(cd "$(dirname "$0")" && pwd); export NODE_PATH=$(npm root -g) LANG=C.UTF-8
start() { T0=$(date +%s.%N)
          ( cd "$APP" && exec Rscript -e "shiny::runApp('.', port=$PORT, launch.browser=FALSE)" ) < /dev/null > "$OUT/$L.server.log" 2>&1 &
          echo $! > "$OUT/$L.pid"
          for i in $(seq 240); do curl -s -o /dev/null "localhost:$PORT" && break; sleep 0.25; done
          UP=$(echo "$(date +%s.%N) - $T0" | bc); }
rss() { ps -o rss= -p "$(cat "$OUT/$L.pid")" | awk '{s+=$1} END {print s}'; }
stop() { kill "$(cat "$OUT/$L.pid")" 2>/dev/null; pkill -f "port=$PORT" 2>/dev/null; sleep 1; }
: > "$OUT/$L.cold.jsonl"
for c in $(seq "$C"); do start; node "$HERE/bench_browser.js" "http://127.0.0.1:$PORT" 1 "$OUT/tmp.json" 2>/dev/null
  python3 -c "import json;r=json.load(open('$OUT/tmp.json'))[0];r['server_start_s']=$UP;print(json.dumps(r))" >> "$OUT/$L.cold.jsonl"; stop; done
start; node "$HERE/bench_browser.js" "http://127.0.0.1:$PORT" 1 "$OUT/tmp.json" 2>/dev/null
echo "{\"rss_kb_after_first_visit\": $(rss)}" > "$OUT/$L.mem.json"
node "$HERE/bench_browser.js" "http://127.0.0.1:$PORT" "$W" "$OUT/$L.warm.json" 2>/dev/null
python3 - "$OUT/$L.mem.json" "$(rss)" <<'P'
import json,sys; d=json.load(open(sys.argv[1])); d['rss_kb_after_warm_runs']=int(sys.argv[2]); json.dump(d,open(sys.argv[1],'w'))
P
stop; rm -f "$OUT/tmp.json" "$OUT/$L.pid"; echo "done $L"
