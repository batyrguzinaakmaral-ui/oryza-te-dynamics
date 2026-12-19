"""F6: breakpoint records vs independent events (counts parsed from the step7/step6 tables)."""
import re, pandas as pd
from common import *

def parse(report):
    t = open(path(report, "events_report.txt")).read()
    inv = re.search(r"inversion\s+records=\s*(\d+) -> independent events=\s*(\d+)", t)
    return int(inv.group(1)), int(inv.group(2))
r40, e40 = parse("te_atlas_step7_nc_mg40")
r20, e20 = parse("te_atlas_step7_nc_mg20")
import sqlite3
con = sqlite3.connect(path("atlas_snapshot.sqlite"))
xr = con.execute("select count(*) from exchange_breakpoints").fetchone()[0]
xe = con.execute("select count(distinct event_id) from exchange_breakpoints").fetchone()[0]
rows = [("Inversions\n(min-genes 40)", r40, e40), ("Inversions\n(min-genes 20)", r20, e20),
        ("Subgenome\nexchanges", xr, xe)]
print(rows)
fig, ax = plt.subplots(figsize=(3.6, 2.6))
x = range(len(rows)); w = 0.38
b1 = ax.bar([i-w/2 for i in x], [r[1] for r in rows], w, color="#bdbdbd", label="breakpoint records")
b2 = ax.bar([i+w/2 for i in x], [r[2] for r in rows], w, color="#31688e", label="independent events")
for b in list(b1)+list(b2): ax.text(b.get_x()+b.get_width()/2, b.get_height()+1.5, int(b.get_height()), ha="center", fontsize=7)
ax.set_xticks(list(x)); ax.set_xticklabels([r[0] for r in rows]); ax.set_ylabel("count")
ax.legend(frameon=False); save(fig, "F6_records_vs_events")
pd.DataFrame(rows, columns=["type", "records", "events"]).to_csv(os.path.join(OUT, "F6_records_vs_events_values.tsv"), sep="\t", index=False)
