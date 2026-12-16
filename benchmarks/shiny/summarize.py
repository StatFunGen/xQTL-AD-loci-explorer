"""Summarize run_bench.sh results: python3 summarize.py results/ > results/summary.md"""
import json, sys, statistics as st, os
R = sys.argv[1]
def load(l, kind):
    p = f"{R}/{l}.{kind}"
    if kind.endswith('jsonl'): return [json.loads(x) for x in open(p) if x.strip()]
    return json.load(open(p))
def q(v, p):
    v = sorted(v); k = (len(v) - 1) * p; f = int(k); c = min(f + 1, len(v) - 1); return v[f] + (v[c] - v[f]) * (k - f)
M = [("Search box usable (s after page start)", "search_ready", 1000),
     ("Genome landscape painted", "landscape", 1000),
     ("Flow figure (Sankey) painted", "sankey", 1000),
     ("Trans tab, first circle", "trans_first", 1000),
     ("Trans, switch to a new locus", "trans_B", 1000),
     ("Trans, back to a locus seen before", "trans_A_again", 1000),
     ("Trans, B again", "trans_B_again", 1000)]
out = ["| Metric | Before median | After median | Change | After p95 | n (before/after) |", "|---|---|---|---|---|---|"]
for kind, title in (("warm.json", "Warm worker, new session"), ("cold.jsonl", "Fresh R process, first visit")):
    b, a = load("before", kind), load("after", kind)
    out.append(f"| **{title}** | | | | | |")
    for name, k, div in M:
        bv = [r[k] / div for r in b if k in r and 'error' not in r]; av = [r[k] / div for r in a if k in r and 'error' not in r]
        if not bv or not av: continue
        mb, ma = st.median(bv), st.median(av)
        out.append(f"| {name} | {mb:.2f} s | {ma:.2f} s | {ma - mb:+.2f} s ({100 * (mb - ma) / mb:.0f}% faster) | {q(av, .95):.2f} s | {len(bv)}/{len(av)} |")
    if kind == "cold.jsonl":
        bs = [r['server_start_s'] for r in b]; as_ = [r['server_start_s'] for r in a]
        out.append(f"| R start + data load (server ready) | {st.median(bs):.2f} s | {st.median(as_):.2f} s | {st.median(as_) - st.median(bs):+.2f} s | {q(as_, .95):.2f} s | {len(bs)}/{len(as_)} |")
errs = {l: sum(1 for r in load(l, "warm.json") + load(l, "cold.jsonl") if 'error' in r) for l in ("before", "after")}
mem = {l: load(l, "mem.json") for l in ("before", "after")}
out.append("")
out.append(f"Failed runs: before {errs['before']}, after {errs['after']}.  ")
out.append("Memory (R process RSS): " + "; ".join(f"{l}: {m['rss_kb_after_first_visit']/1024:.0f} MB after first visit, {m['rss_kb_after_warm_runs']/1024:.0f} MB after warm runs" for l, m in mem.items()))
print("\n".join(out))
