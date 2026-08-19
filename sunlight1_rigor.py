#!/usr/bin/env python3
"""Sunlight-1 robustness battery for the constraint-reassignment result.

Tests whether "Complex IV dual -> 0 on relief, cofactor node dual -> positive" survives:
  (i)   alternative diets
  (ii)  an alternative cellular objective (biomass)
  (iii) loopless (thermodynamic) constraints
  (iv)  parsimonious FBA
  (v)   flux variability at 99% of optimum
"""
import warnings; warnings.filterwarnings("ignore")
import cobra, json, os
from cobra.flux_analysis import pfba, flux_variability_analysis, loopless_solution

HERE = os.path.dirname(os.path.abspath(__file__))
MODEL = os.path.join(HERE, "Human-GEM.xml")
GLC, PAL, GLN, O2, CO2 = "MAR09034", "MAR00611", "MAR09063", "MAR09048", "MAR09058"
CCO, BIOM = "MAR06914", "MAR13082"
ATP_C, ADP_C, PI_C, H2O_C, H_C = "MAM01371c", "MAM01285c", "MAM02751c", "MAM02040c", "MAM02039c"
NODES = {"MAR06911": "riboflavin/FAD", "MAR06918": "coenzyme Q10",
         "MAR06921": "NAD+", "MAR06916": "ATP synthase"}
DIETS = {"balanced": {GLC: 1.0, PAL: 0.3, GLN: 0.3},
         "glucose-only": {GLC: 1.6},
         "fat-heavy": {GLC: 0.3, PAL: 0.9, GLN: 0.3},
         "low-substrate": {GLC: 0.5, PAL: 0.15, GLN: 0.15}}
DARK, TIGHT = 0.60, 0.80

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
def setup(diet="balanced", objective="DM_ATP_c"):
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
    for rid, amt in DIETS[diet].items(): m.reactions.get_by_id(rid).bounds = (-amt, 0)
    m.objective = objective
def solve(caps, diet="balanced", objective="DM_ATP_c"):
    with m:
        setup(diet, objective)
        for rid, c in caps.items(): m.reactions.get_by_id(rid).upper_bound = c
        v = m.slim_optimize()
    return None if v is None or v != v else float(v)
def dual(rid, caps, diet="balanced", objective="DM_ATP_c", eps=0.01):
    b = solve(caps, diet, objective)
    if b is None: return None
    c2 = dict(caps); c2[rid] = caps[rid] + eps
    u = solve(c2, diet, objective)
    if u is None: return None
    return round((u - b) / eps, 4)

out = {}
print("== (i) diet sensitivity ==")
diet_rows = []
for diet in DIETS:
    with m:
        setup(diet); s = m.optimize()
        if s.status != "optimal": print(f"  {diet}: infeasible"); continue
        V = {r: abs(float(s.fluxes[r])) for r in list(NODES) + [CCO]}
    if V[CCO] < 1e-6: print(f"  {diet}: no CcO flux"); continue
    for rid, lab in NODES.items():
        if V[rid] < 1e-6: continue
        caps_d = {CCO: DARK * V[CCO], rid: TIGHT * V[rid]}
        caps_l = {CCO: V[CCO], rid: TIGHT * V[rid]}
        row = {"diet": diet, "node": lab,
               "cco_dark": dual(CCO, caps_d, diet), "cco_relieved": dual(CCO, caps_l, diet),
               "node_dark": dual(rid, caps_d, diet), "node_relieved": dual(rid, caps_l, diet)}
        diet_rows.append(row)
        print(f"  {diet:<14}{lab:<16} CcO {row['cco_dark']} -> {row['cco_relieved']}"
              f"   node {row['node_dark']} -> {row['node_relieved']}")
out["diet_sensitivity"] = diet_rows

print("\n== (ii) alternative objective: biomass ==")
obj_rows = []
try:
    with m:
        setup("balanced", BIOM); s = m.optimize()
        Vb = {r: abs(float(s.fluxes[r])) for r in list(NODES) + [CCO]} if s.status == "optimal" else None
    if Vb and Vb[CCO] > 1e-6:
        for rid, lab in NODES.items():
            if Vb[rid] < 1e-6: continue
            cd = {CCO: DARK * Vb[CCO], rid: TIGHT * Vb[rid]}
            cl = {CCO: Vb[CCO], rid: TIGHT * Vb[rid]}
            row = {"node": lab, "cco_dark": dual(CCO, cd, "balanced", BIOM),
                   "cco_relieved": dual(CCO, cl, "balanced", BIOM),
                   "node_relieved": dual(rid, cl, "balanced", BIOM)}
            obj_rows.append(row); print(f"  {lab:<16} CcO {row['cco_dark']} -> {row['cco_relieved']}"
                                        f"   node -> {row['node_relieved']}")
    else:
        print("  biomass objective carries no CcO flux under this medium")
except Exception as e:
    print("  biomass objective unavailable:", e)
out["objective_sensitivity"] = obj_rows

print("\n== (iii) loopless and (iv) pFBA at the key operating points ==")
lp = {}
with m:
    setup(); s = m.optimize(); VC = abs(float(s.fluxes[CCO]))
for state, f in (("dark", DARK), ("relieved", 1.00)):
    with m:
        setup(); m.reactions.get_by_id(CCO).upper_bound = f * VC
        base = m.optimize()
        ll = loopless_solution(m)
        pf = pfba(m)
        lp[state] = {"fba": round(float(base.objective_value), 4),
                     "loopless_atp": round(float(ll.fluxes["DM_ATP_c"]), 4),
                     "pfba_atp": round(float(pf.fluxes["DM_ATP_c"]), 4),
                     "pfba_cco": round(float(pf.fluxes[CCO]), 4)}
    print(f"  {state:<9} FBA {lp[state]['fba']}  loopless {lp[state]['loopless_atp']}"
          f"  pFBA {lp[state]['pfba_atp']}  (CcO {lp[state]['pfba_cco']})")
out["loopless_pfba"] = lp

print("\n== (v) FVA at 99% of optimum ==")
fva = {}
for state, f in (("dark", DARK), ("relieved", 1.00)):
    with m:
        setup(); m.reactions.get_by_id(CCO).upper_bound = f * VC
        rl = [m.reactions.get_by_id(r) for r in list(NODES) + [CCO]]
        res = flux_variability_analysis(m, reaction_list=rl, fraction_of_optimum=0.99, processes=1)
    fva[state] = {i: [round(float(res.minimum[i]), 4), round(float(res.maximum[i]), 4)]
                  for i in res.index}
    print(f"  {state}:")
    for i, v in fva[state].items():
        print(f"     {i} {NODES.get(i,'Complex IV'):<16} [{v[0]}, {v[1]}]")
out["fva_99"] = fva

json.dump(out, open(os.path.join(HERE, "sunlight1_rigor.json"), "w"), indent=1)
print("\nwrote sunlight1_rigor.json")
