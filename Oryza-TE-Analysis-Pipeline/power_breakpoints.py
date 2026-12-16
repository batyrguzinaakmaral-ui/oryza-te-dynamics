"""Python port of R/01_power_breakpoints.R: ratio of means over independent events, bootstrap CI, minimum detectable effect.
Writes <OUT>/power_breakpoints_nc.tsv and <OUT>/power_inv.json. Usage: python3 power_breakpoints.py [FROZEN] [OUT]"""
import json, numpy as np, pandas as pd
from common import *
B = 10000
Kz = 1.6448536269514722 + 0.8416212335729143      # alpha .05 one-sided, power .80
CLS = {"all": "All TE", "LTR": "LTR", "DNA": "DNA", "intact": "Intact"}
rng = np.random.default_rng(1)

def rd(*p): return pd.read_csv(path(*p), sep="\t")

def per_event(per, ev, type_keep=None):
    ev = ev.assign(species=ev["query"], bp_start=ev["bp_start"].astype(float))[["species", "q_chr", "bp_start", "event_id"]]
    d = per.assign(bp_start=per["bp_start"].astype(float)).merge(ev, on=["species", "q_chr", "bp_start"])
    return d[d["type"].isin(type_keep)] if type_keep else d

def boot(d, cl):
    e = d.groupby("event_id").agg(o=(f"obs_{cl}", "mean"), n=(f"local_null_{cl}", "mean"))
    r0 = e.o.sum() / e.n.sum(); idx = rng.integers(0, len(e), (B, len(e)))
    bs = e.o.values[idx].sum(1) / e.n.values[idx].sum(1)
    se = np.std(np.log(bs[bs > 0]), ddof=1)
    return dict(class_=cl, n_events=len(e), ratio=r0, lo=np.quantile(bs, .025), hi=np.quantile(bs, .975),
                mde_up=np.exp(Kz * se), mde_dn=np.exp(-Kz * se))

sets = {
 "Exchange (subgenome swaps)": per_event(rd("exchange_step6w_per_bp_nc.tsv"), rd("te_atlas_step10_nc", "breakpoints_subgenome.tsv")),
 "Inversions, min-genes 40": per_event(rd("te_atlas_step6w_nc_mg40", "te_at_breakpoints_per_bp.tsv"),
                                       rd("te_atlas_step7_nc_mg40", "breakpoints_with_events.tsv"), ["inversion"]),
 "Inversions, min-genes 20": per_event(rd("te_atlas_step6w_nc_mg20", "te_at_breakpoints_per_bp.tsv"),
                                       rd("te_atlas_step7_nc_mg20", "breakpoints_with_events.tsv"), ["inversion"]),
}
rows = []
for s, d in sets.items():
    for cl in CLS:
        r = boot(d, cl); r["set"] = s; r["class"] = CLS[cl]; r.pop("class_"); rows.append(r)
res = pd.DataFrame(rows)[["set", "class", "n_events", "ratio", "lo", "hi", "mde_up", "mde_dn"]]
res.to_csv(os.path.join(OUT, "power_breakpoints_nc.tsv"), sep="\t", index=False)
print(res.round(3).to_string())
