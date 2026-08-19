#!/usr/bin/env python3
"""Sunlight-1: the cofactor-limited ceiling, computed without any photon model.

Relieving the Complex IV (cytochrome c oxidase) capacity bound does not raise ATP without
limit. It reassigns the binding limitation onto whichever cofactor-dependent respiratory
node is tightest for that individual, and that node sets the ceiling on the response.

Cofactor -> reaction mapping (metabolite identities verified in the SBML):
  riboflavin / FAD   MAR06911  FADH2 + ubiquinone <=> FAD + ubiquinol
  coenzyme Q10       MAR06918  ubiquinol + 2 ferricytochrome c -> ubiquinone + 2 ferrocytochrome c  (Complex III)
  NAD+               MAR06921  NADH + ubiquinone -> NAD+ + ubiquinol                                (Complex I)
  copper             MAR06914  4 ferrocytochrome c + O2 -> 4 ferricytochrome c + 2 H2O              (Complex IV)
  (also reported)    MAR06916  ATP synthase;  MAR04652  Complex II (succinate:quinone)

Outputs: sunlight1_relief_sweep.csv, sunlight1_reassignment.csv,
         sunlight1_double_dissociation.csv, sunlight1_cofactor_ceiling.json
"""
import warnings; warnings.filterwarnings("ignore")
import cobra, json, csv, os

MODEL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Human-GEM.xml")
GLC, PAL, GLN, O2, CO2 = "MAR09034", "MAR00611", "MAR09063", "MAR09048", "MAR09058"
CCO = "MAR06914"
ATP_C, ADP_C, PI_C, H2O_C, H_C = "MAM01371c", "MAM01285c", "MAM02751c", "MAM02040c", "MAM02039c"

NODES = {
    "MAR06911": "riboflavin/FAD (FADH2:ubiquinone)",
    "MAR06918": "coenzyme Q10 (Complex III)",
    "MAR06921": "NAD+ (Complex I)",
    "MAR06916": "ATP synthase",
    "MAR04652": "Complex II (succinate:quinone)",
    "MAR06912": "mitochondrial pyrophosphatase",
}
DIET = {GLC: 1.0, PAL: 0.3, GLN: 0.3}
DARK_FRACTION = 0.60
TIGHT = 0.80

m = cobra.io.read_sbml_model(MODEL)
dm = cobra.Reaction("DM_ATP_c"); dm.lower_bound, dm.upper_bound = 0, 1000
dm.add_metabolites({m.metabolites.get_by_id(ATP_C): -1, m.metabolites.get_by_id(H2O_C): -1,
                    m.metabolites.get_by_id(ADP_C): 1, m.metabolites.get_by_id(PI_C): 1,
                    m.metabolites.get_by_id(H_C): 1})
m.add_reactions([dm])

def _ex(*frags):
    for f in frags:
        f = f.lower()
        hits = [e for e in m.exchanges if f in (e.name or "").lower()]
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
    m.reactions.get_by_id(O2).bounds = (-1000, 0)
    m.reactions.get_by_id(CO2).bounds = (0, 1000)
    if LAC is not None: LAC.bounds = (0, 1000)
    for rid, amt in DIET.items(): m.reactions.get_by_id(rid).bounds = (-amt, 0)
    m.objective = "DM_ATP_c"

def solve(caps):
    with m:
        setup()
        for rid, c in caps.items():
            m.reactions.get_by_id(rid).upper_bound = c
        v = m.slim_optimize()
    return None if v is None or v != v else float(v)

def marginal(rid, caps, eps=0.01):
    b = solve(caps)
    c2 = dict(caps); c2[rid] = caps[rid] + eps
    u = solve(c2)
    if b is None or u is None: return b, None
    return b, round((u - b) / eps, 4)

# reference optimum
with m:
    setup(); s = m.optimize()
    CEILING = float(s.objective_value)
    V = {rid: abs(float(s.fluxes[rid])) for rid in list(NODES) + [CCO]}
V_CCO = V[CCO]
print(f"replete ceiling      {CEILING:.4f} ATP")
print(f"Complex IV flux      {V_CCO:.4f}")

out = {"replete_ceiling": round(CEILING, 4), "cco_flux": round(V_CCO, 4),
       "dark_fraction": DARK_FRACTION, "tight_fraction": TIGHT,
       "node_flux": {k: round(v, 4) for k, v in V.items()}}

# ---- 1. relief sweep: ATP vs Complex IV bound, per individual ----
FRACS = [round(0.40 + 0.06 * i, 4) for i in range(21)]     # 0.40 .. 1.60
SWEEP_NODES = [None, "MAR06916", "MAR06918", "MAR06921", "MAR06911"]
sweep = []
print("\nrelief sweep")
for node in SWEEP_NODES:
    label = "replete" if node is None else NODES[node]
    for f in FRACS:
        caps = {CCO: f * V_CCO}
        if node: caps[node] = TIGHT * V[node]
        atp = solve(caps)
        sweep.append({"individual": label, "node": node or "", "cco_fraction": f,
                      "cco_bound": round(f * V_CCO, 4),
                      "atp": None if atp is None else round(atp, 4)})
    print(f"  {label:<38} plateau {sweep[-1]['atp']}")
out["sweep_points"] = len(sweep)

# ---- 2. reassignment: duals dark vs relieved ----
reassign = []
print("\nreassignment (dark -> relieved)")
for node, label in NODES.items():
    row = {"node": node, "label": label}
    for state, f in (("dark", DARK_FRACTION), ("light", 1.00)):
        caps = {CCO: f * V_CCO, node: TIGHT * V[node]}
        atp, d_cco = marginal(CCO, caps)
        _, d_node = marginal(node, caps)
        row[f"{state}_atp"] = round(atp, 4)
        row[f"{state}_dual_cco"] = d_cco
        row[f"{state}_dual_node"] = d_node
    row["response"] = round(row["light_atp"] - row["dark_atp"], 4)
    reassign.append(row)
    print(f"  {label:<38} CcO {row['dark_dual_cco']:>6} -> {row['light_dual_cco']:<6}"
          f" node {row['dark_dual_node']:>6} -> {row['light_dual_node']:<6}"
          f" ceiling {row['light_atp']}")
out["reassignment"] = reassign

# ---- 3. double dissociation ----
dd = []
print("\ndouble dissociation")
for node, label in NODES.items():
    base = solve({CCO: V_CCO, node: TIGHT * V[node]})
    for corr in NODES:
        caps = {CCO: V_CCO, node: TIGHT * V[node]}
        if corr == node: caps[node] = V[node]
        else: caps[corr] = V[corr]
        atp = solve(caps)
        dd.append({"limited_at": label, "corrected": NODES[corr],
                   "matched": corr == node, "limited_atp": round(base, 4),
                   "atp": round(atp, 4), "restored": round(atp - base, 4)})
    hits = [d for d in dd if d["limited_at"] == label]
    on = [d["atp"] for d in hits if d["matched"]][0]
    off = sorted({d["atp"] for d in hits if not d["matched"]})
    print(f"  {label:<38} limited {base:.4f}  correct-match {on}  correct-other {off}")
out["double_dissociation_rows"] = len(dd)

def dump(rows, name):
    with open(name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("wrote", name)

dump(sweep, "sunlight1_relief_sweep.csv")
dump(reassign, "sunlight1_reassignment.csv")
dump(dd, "sunlight1_double_dissociation.csv")
json.dump(out, open("sunlight1_cofactor_ceiling.json", "w"), indent=1)
print("wrote sunlight1_cofactor_ceiling.json")
