"""Summarise a fixed_*.log or climb_*.log into a markdown table."""
import sys, json

rows = []
for line in open(sys.argv[1], encoding="utf-8"):
    line = line.strip()
    if not line.startswith("{"):
        continue
    r = json.loads(line)
    if "pattern" not in r:
        continue
    b, lg = r["best"], r.get("log") or {}
    rows.append((r["pattern"], r["split"], b.get("th"), b.get("loss_n", 0), b.get("rho", 0), b.get("z_p", 0),
                 r["best_frac"]["th"], r["best_frac"]["frac"], lg.get("loss_n", 0), lg.get("frac", 0)))

print("| pattern | split | best angle | loss/n | rho | z_p | angle of max frac | max frac | log: loss/n | log: frac |")
print("|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print("| %s | %.2f | %.3f | %.2e | %.4f | %.4f | %.3f | %.5f | %.2e | %.5f |" % r)
best = max(rows, key=lambda r: r[3])
print("\nlargest loss/n: %s split %.2f angle %.3f: %.3e (log direction, same split: %.3e)" % (best[0], best[1], best[2], best[3], best[8]))
nonlog = [r for r in rows if r[2] and r[2] > 0 and r[0] != "log"]  # pattern "log" has c = 0: every angle is the log direction
if nonlog:
    b2 = max(nonlog, key=lambda r: r[3])
    print("largest loss/n with a non-log direction (angle > 0): %s split %.2f angle %.3f: %.3e" % (b2[0], b2[1], b2[2], b2[3]))
