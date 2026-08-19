#!/usr/bin/env python3
"""Sunlight-1 Figures 3-4: cofactor titration and responder rescue. No photon model.

Fig 3: response amplitude D = ATP(relieved) - ATP(dark) as each cofactor node's capacity
       is titrated, the others held replete.
Fig 4: a population of virtual individuals sampled over the four node capacities,
       classified responder / non-responder, then rescued at the model-identified node
       versus an unrelated node.
"""
import warnings; warnings.filterwarnings("ignore")
import cobra, json, csv, os, random
random.seed(20260819)

HERE = os.path.dirname(os.path.abspath(__file__))
MODEL = os.path.join(HERE, "Human-GEM.xml")
GLC, PAL, GLN, O2, CO2 = "MAR09034", "MAR00611", "MAR09063", "MAR09048", "MAR09058"
CCO = "MAR06914"
ATP_C, ADP_C, PI_C, H2O_C, H_C = "MAM01371c", "MAM01285c", "MAM02751c", "MAM02040c", "MAM02039c"
NODES = {"MAR06911": "riboflavin/FAD", "MAR06918": "coenzyme Q10",
         "MAR06921": "NAD+", "MAR06916": "ATP synthase"}
DIET = {GLC: 1.0, PAL: 0.3, GLN: 0.3}
DARK = 0.60

m = cobra.io.read_sbml_model(MODEL)
dm = cobra.Reaction("DM_ATP_c"); dm.lower_bound, dm.upper_bound = 0, 1000
dm.add_metabolites({m.metabolites.get_by_id(ATP_C): -1, m.metabolites.get_by_id(H2O_C): -1,
                    m.metabolites.get_by_id(ADP_C): 1, m.metabolites.get_by_id(PI_C): 1,
                    m.metabolites.get_by_id(H_C): 1})
m.add_reactions([dm])
def _ex(*frags):
    for f in frags:
        f = f.lower(); hits = [e for e in m.exchanges if f in (e.name or "").lower()]
        if hits: return sorted(hits, key=lambda e: len(e.name))[0]
LAC = _ex("(s)-lactate", "lactate")
def setup():
    for r in m.reactions:
        if r.boundary: r.bounds = (0, 0)
    for mid in ("H2O", "H+", "phosphate"):
        e = _ex(mid)
        if e is not None: e.bounds = (-1000, 1000)
    for mid in ("urea", "ammonia"):
        e = _ex(mid)
        if e is not None: e.bounds = (0, 1000)
    m.reactions.get_by_id(O2).bounds = (-1000, 0); m.reactions.get_by_id(CO2).bounds = (0, 1000)
    if LAC is not None: LAC.bounds = (0, 1000)
    for rid, amt in DIET.items(): m.reactions.get_by_id(rid).bounds = (-amt, 0)
    m.objective = "DM_ATP_c"
def solve(caps):
    with m:
        setup()
        for rid, c in caps.items(): m.reactions.get_by_id(rid).upper_bound = c
        v = m.slim_optimize()
    return None if v is None or v != v else float(v)

with m:
    setup(); s = m.optimize()
    CEIL = float(s.objective_value)
    V = {rid: abs(float(s.fluxes[rid])) for rid in list(NODES) + [CCO]}
VC = V[CCO]
print(f"ceiling {CEIL:.4f}  CcO {VC:.4f}")

# ---- Fig 3: titration ----
tit = []
FR = [round(0.30 + 0.05 * i, 3) for i in range(15)]
print("\ntitration")
for rid, lab in NODES.items():
    for f in FR:
        dark = solve({CCO: DARK * VC, rid: f * V[rid]})
        light = solve({CCO: VC, rid: f * V[rid]})
        tit.append({"node": rid, "label": lab, "capacity_fraction": f,
                    "atp_dark": round(dark, 4), "atp_relieved": round(light, 4),
                    "response": round(light - dark, 4)})
    print(f"  {lab:<16} response {tit[-15]['response']:.2f} -> {tit[-1]['response']:.2f}")

# ---- Fig 4: virtual individuals + rescue ----
pop = []
FULL = solve({CCO: VC}) - solve({CCO: DARK * VC})
THRESH = 0.80 * FULL
print(f"\nfull-relief response {FULL:.4f}; responder threshold {THRESH:.4f}")
ids = list(NODES)
for i in range(60):
    prof = {rid: round(random.uniform(0.55, 1.0), 3) for rid in ids}
    caps_d = {CCO: DARK * VC}; caps_l = {CCO: VC}
    for rid, f in prof.items():
        caps_d[rid] = f * V[rid]; caps_l[rid] = f * V[rid]
    resp = solve(caps_l) - solve(caps_d)
    limiter = min(ids, key=lambda r: prof[r])
    row = {"individual": i, "response": round(resp, 4),
           "responder": resp >= THRESH, "tightest_node": NODES[limiter]}
    for rid in ids: row[f"cap_{NODES[rid]}"] = prof[rid]
    if not row["responder"]:
        fixed = dict(caps_l); fixed[limiter] = V[limiter]
        row["rescue_matched"] = round(solve(fixed) - solve(caps_d), 4)
        other = [r for r in ids if r != limiter][i % 3]
        un = dict(caps_l); un[other] = V[other]
        row["rescue_unrelated"] = round(solve(un) - solve(caps_d), 4)
    else:
        row["rescue_matched"] = None; row["rescue_unrelated"] = None
    pop.append(row)
    if i % 10 == 0: print(f"  individual {i:2d} response {resp:7.3f} responder={row['responder']}")

nr = [p for p in pop if not p["responder"]]
print(f"\nnon-responders {len(nr)}/{len(pop)}")
if nr:
    import statistics as st
    print(f"  mean response          {st.mean(p['response'] for p in nr):.3f}")
    print(f"  after matched rescue   {st.mean(p['rescue_matched'] for p in nr):.3f}")
    print(f"  after unrelated rescue {st.mean(p['rescue_unrelated'] for p in nr):.3f}")

def dump(rows, name):
    with open(os.path.join(HERE, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("wrote", name)
dump(tit, "sunlight1_titration.csv")
dump(pop, "sunlight1_population.csv")
json.dump({"ceiling": round(CEIL,4), "full_response": round(FULL,4),
           "threshold": round(THRESH,4), "n_nonresponders": len(nr), "n": len(pop)},
          open(os.path.join(HERE, "sunlight1_titration.json"), "w"), indent=1)
print("wrote sunlight1_titration.json")
