#!/usr/bin/env python3
"""WRF-Chem-rule run config: a section stays in the phase its last MESA solve left it in (run config only; idempotent).

  keep_section_phase.py <in run config> <out run config>

WRF-Chem finds a section's phase (jaerosolstate: all solid, all liquid or mixed) in mesa_ptc's last pass and keeps it
until the next solve: ASTEM's fluxes and trace absorptions, the non-volatile stage, the wet diameter of the
mass-transfer coefficients and the stored water read the kept value. Aerosol.section_phase reads it in the wrf-chem
mode (substep_phase_held = 1) from two held indicators, which each MESA solve of the schedule writes here through
EarthSciIntegrator's `last_pass` (D221): Aerosol.left_solid <- Ps.left_all_solid, Aerosol.left_liquid <-
Ps.left_all_liquid. A solve that stops at its 80th pass leaves the section mixed, as in WRF-Chem.

`last_pass` evaluates at the salts the pass started from, before the pass dissolves small undersaturated salts, while
mesa_ptc classifies the section after dissolving them. The model's indicator therefore holds that dissolution itself
(mesa_salt_equilibrium.esm mass_solid_left).

mesa_solve, the last aerosol_phase_state before the sub-steps, writes the hysteresis leg too (upper where the section
is left all liquid, Aerosol.phase_jhyst_stored), in place of the map jhyst_store that followed it.
"""
import json
import sys

src, dst = sys.argv[1:3]
rc = json.load(open(src))
PHASE = {"Aerosol.left_solid": "Ps.left_all_solid", "Aerosol.left_liquid": "Ps.left_all_liquid"}
SOLVES = {"mesa_entry": PHASE, "mesa_solve": {**PHASE, "Aerosol.phase_jhyst_stored": "Ps.left_all_liquid"},
          "mesa_phase": PHASE}
done = set()


def edit(seq):
    seq[:] = [n for n in seq if n.get("id") != "jhyst_store"]
    for n in seq:
        if n.get("id") in SOLVES:
            n["method"]["relax"].setdefault("last_pass", {}).update(SOLVES[n["id"]])
            done.add(n["id"])
        edit(n.get("sequence", []))
        edit(n.get("subcycle", {}).get("sequence", []))


edit(rc["schedule"]["sequence"])
assert done == set(SOLVES), done
rc["operators"].pop("jhyst_store", None)
json.dump(rc, open(dst, "w"), indent=1, ensure_ascii=False)
print("ok", dst, sorted(done))
