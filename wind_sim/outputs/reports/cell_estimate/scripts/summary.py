import sys, json
for l in sys.stdin:
    if not l.startswith('{'): continue
    r = json.loads(l)
    print(f"{r['case'][:30]:30s} act {r['actual']:>9,} old {r['old_rel_err']:+.3f} new {r['new_estimate']:>9,} {r['new_rel_err']:+.3f} | peak {r['actual_peak']:>9,} new {r['new_before_removal']:>9,} {r['new_peak_rel_err']:+.3f} | {r['seconds']} s")
    print("   new", r['by_level_new']); print("   act", r['by_level_actual'])
