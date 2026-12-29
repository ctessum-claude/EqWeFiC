#!/usr/bin/env python3
"""Case-only diagnostic (multi-step comparison case, like Aerosol.water_out): Aerosol.water_out_phase.

usage: add_water_phase_diag.py <case>   (idempotent)

water_out_phase = water_out, 0 where the section is all solid (section_phase = 1).
A WRF-rule run config (mk_r3_wrf.py) maps it into water_out right after the post-sub-step MESA phase update
(mesa_phase): WRF-Chem's ASTEM_update_phase_eqblm calls adjust_solid_aerosol, which sets water_a = 0, in a
section it turns all solid.
"""
import json
import sys
from pathlib import Path

p = Path(sys.argv[1]) / "couplings/eqatmchem_scm_aerosol.esm"
d = json.load(open(p))
a = d["models"]["Aerosol"]
assert "water_out" in a["variables"] and "section_phase" in a["variables"]
a["variables"]["water_out_phase"] = {
    "type": "unknown", "units": "mol/mol", "shape": ["lev", "bin"],
    "description": "DIAGNOSTIC (multi-step comparison case only): water_out, 0 where the section is all "
                   "solid (section_phase = 1) (WRF-Chem's adjust_solid_aerosol after "
                   "ASTEM_update_phase_eqblm); a map's source."}
ix = lambda *x: {"op": "index", "args": list(x)}
eq = {"lhs": "water_out_phase", "rhs": {"op": "faq", "output_idx": ["k", "b"], "args": [],
      "ranges": {"k": {"from": "lev"}, "b": {"from": "bin"}},
      "expr": {"op": "ifelse", "args": [{"op": "==", "args": [ix("section_phase", "k", "b"), 1.0]},
                                        0.0, ix("water_out", "k", "b")]}}}
a["equations"] = [e for e in a["equations"] if e.get("lhs") != "water_out_phase"] + [eq]
json.dump(d, open(p, "w"), indent=2, ensure_ascii=False)
print("ok", p)
