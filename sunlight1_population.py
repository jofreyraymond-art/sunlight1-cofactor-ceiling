#!/usr/bin/env python3
"""Sunlight-1 Figure 4: responder classification and node-specific rescue.

Each virtual individual has one primary limiting node drawn tight and the remaining
nodes near-replete, which is the premise the paper states (an individual-specific
limiting cofactor). Individuals are classified responder / non-responder against a
threshold set a priori at 80% of the replete response, then rescued at the
model-identified node versus an unrelated node.
"""
import warnings; warnings.filterwarnings("ignore")
import cobra, json, csv, os, random, statistics as st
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
def _ex(*f):
    for x in f:
        x = x.lower(); h = [e for e in m.exchanges if x in (e.name or "").lower()]
        if h: return sorted(h, key=lambda e: len(e.name))[0]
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
    for rid, a in DIET.items(): m.reactions.get_by_id(rid).bounds = (-a, 0)
    m.objective = "DM_ATP_c"
def solve(caps):
    with m:
        setup()
        for rid, c in caps.items(): m.reactions.get_by_id(rid).upper_bound = c
        v = m.slim_optimize()
    return None if v is None or v != v else float(v)

with m:
    setup(); s = m.optimize()
    V = {r: abs(float(s.fluxes[r])) for r in list(NODES) + [CCO]}
VC = V[CCO]
FULL = solve({CCO: VC}) - solve({CCO: DARK * VC})
THRESH = 0.80 * FULL
print(f"replete response {FULL:.4f}   responder threshold {THRESH:.4f}")

ids = list(NODES); pop = []
for i in range(64):
    primary = ids[i % 4]
    prof = {r: round(random.uniform(0.88, 1.0), 3) for r in ids}
    prof[primary] = round(random.uniform(0.40, 1.0), 3)
    cd = {CCO: DARK * VC}; cl = {CCO: VC}
    for r, f in prof.items(): cd[r] = f * V[r]; cl[r] = f * V[r]
    d0 = solve(cd); resp = solve(cl) - d0
    row = {"individual": i, "primary_node": NODES[primary],
           "primary_capacity": prof[primary], "response": round(resp, 4),
           "responder": resp >= THRESH}
    if not row["responder"]:
        fx = dict(cl); fx[primary] = V[primary]
        row["rescue_matched"] = round(solve(fx) - d0, 4)
        other = [r for r in ids if r != primary][i % 3]
        un = dict(cl); un[other] = V[other]
        row["rescue_unrelated"] = round(solve(un) - d0, 4)
        row["unrelated_node"] = NODES[other]
    else:
        row["rescue_matched"] = row["rescue_unrelated"] = None; row["unrelated_node"] = ""
    pop.append(row)
    if i % 8 == 0: print(f"  {i:2d} {NODES[primary]:<16} cap {prof[primary]:.2f} resp {resp:7.3f} responder={row['responder']}")

nr = [p for p in pop if not p["responder"]]
print(f"\nresponders {len(pop)-len(nr)}/{len(pop)}   non-responders {len(nr)}")
if nr:
    mm = st.mean(p["rescue_matched"] for p in nr); uu = st.mean(p["rescue_unrelated"] for p in nr)
    b = st.mean(p["response"] for p in nr)
    conv = sum(1 for p in nr if p["rescue_matched"] >= THRESH)
    convu = sum(1 for p in nr if p["rescue_unrelated"] >= THRESH)
    print(f"  baseline response       {b:.3f}")
    print(f"  matched rescue          {mm:.3f}   converted to responder: {conv}/{len(nr)}")
    print(f"  unrelated rescue        {uu:.3f}   converted to responder: {convu}/{len(nr)}")
    print(f"  matched/unrelated gain  {(mm-b)/(uu-b) if uu>b else float('inf'):.2f}x")
with open(os.path.join(HERE, "sunlight1_population.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(pop[0].keys())); w.writeheader(); w.writerows(pop)
json.dump({"replete_response": round(FULL,4), "threshold": round(THRESH,4),
           "n": len(pop), "n_nonresponders": len(nr)},
          open(os.path.join(HERE, "sunlight1_population.json"), "w"), indent=1)
print("wrote sunlight1_population.csv / .json")
