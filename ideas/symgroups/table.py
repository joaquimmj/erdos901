"""Print the (group, v, status) table of all CEGAR runs in out_n5/ and out_n6/."""
import json, glob, collections, sys
for N in (5, 6):
    # out_n{N}_long (longer budgets) overrides out_n{N} for the same (group, v)
    best = {}
    for f in sorted(glob.glob(f"{sys.path[0]}/out_n{N}/n{N}_*.json")) + sorted(glob.glob(f"{sys.path[0]}/out_n{N}_long/n{N}_*.json")):
        r = json.load(open(f)); best[(r['group'], r['v'])] = r
    rs = list(best.values())
    print(f"## n={N}, target {50 if N == 5 else 146}: {len(rs)} runs, {dict(collections.Counter(r['status'] for r in rs))}")
    for r in sorted(rs, key=lambda r: (r['v'], r['group'])):
        print(f"{r['group']:16s} v={r['v']:2d} {r['status']:22s} {r['seconds']:6.1f}s"
              + (f" last_master={r.get('last_master_cost')}" if r['status'] != 'infeasible_at_target' else "")
              + (f" FOUND {r['edges']}" if 'edges' in r else ""))
