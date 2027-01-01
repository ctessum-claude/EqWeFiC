"""MESA's tolerance-mode equilibrium with each solid salt as a fraction of the most the section can form.

usage: python3 add_mesa_salt_fraction.py <case dir> <run config> [<solve scale of the fraction, default 1e-3>]

A RECORD OF A STUDY, not part of any case build: the form waits for the maintainer's choice. It edits a tolerance-mode
case directory in place (a private copy with components/ and couplings/, as case/set_case_mode.py tolerance leaves it);
<run config> is the name of a run configuration in its couplings/. Apply it once. It must not be applied to a case of
the WRF-Chem-rule mode, whose relaxation steps in amounts.

THE PROBLEM. Eq.liquid_shortfall divides by cp_liquid_floor * a_t_i wherever the total a_t_i of species i is above zero.
Its derivative by a solid amount is nu_si / (cp_liquid_floor a_t_i), which overflows below a_t_i = 5.6e-303 nmol/m3
(Eq.q_liquid's nu_si / a_t_i below 5.6e-309). Transport into air free of one species leaves such totals. Insoluble CaSO4
holds the calcium, so calcium is below the floor from the first iteration and mesa_entry fails there.

THE FORM. With E_max_s = Eq.e_salt_max_s the unknown is x_s = E_s / E_max_s, 0 <= x_s <= 1, and
    salt_share_si   = nu_si E_max_s / a_t_i           (at most 1; 0 for a species the section does not hold)
    q_liquid_i      = 1 - insoluble_share_i - sum_s salt_share_si x_s
    a_l_floor_i     = a_t_i max(q_liquid_i, delta),   liquid_shortfall_i = min(0, q_liquid_i - delta) / delta
    cp_pull_s       = -x_s
with delta = cp_liquid_floor. Then |dq/dx| <= 1 and |dshortfall/dx| <= 1/delta at any total; no threshold enters. At a
total of zero E_max_s = 0 and the salt is undersaturated, so x_s = 0 and the amount is 0.

The rest of the model goes on reading the solid amount, constant between two solves: the map solid_salts writes
Mesa.e_salt = x_salt e_salt_max right after each MESA solve.
"""
import json
import sys
from pathlib import Path

C, CONFIG = Path(sys.argv[1]), sys.argv[2]
SCALE = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-3


def op(o, *a):
    return {"op": o, "args": list(a)}


def ix(*a):
    return op("index", *a)


def ife(c, a, b):
    return op("ifelse", c, a, b)


def faq(out, ranges, expr, reduce=None):
    f = {"op": "faq", "output_idx": out, "args": [], "ranges": {k: {"from": v} for k, v in ranges.items()}, "expr": expr}
    if reduce:
        f["reduce"] = reduce
    return f


def nu(s):
    return faq([], {"j": "ion"}, op("*", ix("tp.stoich", s, "j"), ix("mp.ion_species", "j", "i")), "+")


def unknown(units, shape, description, **more):
    return {"type": "unknown", "units": units, "shape": shape, **more, "description": description}


KBI = {"k": "lev", "b": "bin", "i": "sp"}
KBS = {"k": "lev", "b": "bin", "s": "salt"}
SALT = ["lev", "bin", "salt"]

# ------------------------------------------------------------------ the component
p = C / "components/aerosol/mosaic/mesa_salt_equilibrium.esm"
doc = json.loads(p.read_text())
m = next(iter(doc["models"].values()))
if "x_salt" in m["variables"]:
    raise SystemExit(f"{p}: applied already")
m["variables"].update({
    "x_salt": {"type": "parameter", "units": "1", "shape": SALT, "default": 0.0,
               "description": "The solid salts as fractions of the most the section can form (coupled from Mesa.x_salt)."},
    "salt_share": unknown("1", SALT + ["sp"], "The share of species i's total that salt s holds at its largest, nu_si "
                          "e_salt_max_s / a_t_i: 1 for the salt's limiting species, at most 1 for the others, 0 for a "
                          "species the section does not hold."),
    "insoluble_share": unknown("1", ["lev", "bin", "sp"], "The share of species i's total in the insoluble solids "
                               "(CaSO4, CaCO3)."),
})
total, q, delta = ix("a_t", "k", "b", "i"), ix("q_liquid", "k", "b", "i"), "cp_liquid_floor"
held = op(">", total, 0.0)
new = {
    "salt_share": faq(["k", "b", "s", "i"], {**KBS, "i": "sp"},
                      ife(held, op("/", op("*", nu("s"), ix("e_salt_max", "k", "b", "s")), total), 0.0)),
    "insoluble_share": faq(["k", "b", "i"], KBI, ife(held, op("/", faq([], {"e": "el"}, ife(
        op(">", "e", 15), op("*", ix("elec_s", "k", "b", "e"), nu("e")), 0.0), "+"), total), 0.0)),
    "q_liquid": faq(["k", "b", "i"], KBI, op("-", op("-", 1.0, ix("insoluble_share", "k", "b", "i")), faq(
        [], {"s": "salt"}, op("*", ix("salt_share", "k", "b", "s", "i"), ix("x_salt", "k", "b", "s")), "+"))),
    "a_l_floor": faq(["k", "b", "i"], KBI, op("*", total, op("max", q, delta))),
    "liquid_shortfall": faq(["k", "b", "i"], KBI, op("/", op("min", 0.0, op("-", q, delta)), delta)),
    "cp_pull": faq(["k", "b", "s"], KBS, op("-", ix("x_salt", "k", "b", "s"))),
}
eqs = m["equations"]
i = next(j for j, e in enumerate(eqs) if e["lhs"] == "q_liquid")
eqs[i:i] = [{"lhs": "salt_share", "rhs": None}, {"lhs": "insoluble_share", "rhs": None}]
for e in eqs:
    if isinstance(e["lhs"], str) and e["lhs"] in new:
        e["rhs"] = new.pop(e["lhs"])
assert not new, new.keys()
p.write_text(json.dumps(doc, indent=1))

# ------------------------------------------------------------------ the unknown and the amount
p = C / "couplings/mosaic_mesa_equilibrium.esm"
doc = json.loads(p.read_text())
m = doc["models"]["Mesa"]
m["variables"]["x_salt"] = unknown("1", SALT, "THE UNKNOWNS: each solid salt as a fraction of the most the section's "
                                   "totals can form (e_salt_max).", default=0.0, lb=0, ub=1)
m["variables"]["e_salt"] = unknown("nmol/m^3", SALT, "The solid amount of each salt the section holds: what the last "
                                   "equilibrium left (e_salt_solved), unchanged until the next.", default=0.0)
m["variables"]["e_salt_solved"] = unknown("nmol/m^3", SALT, "The solid amount of each salt at the equilibrium, x_salt "
                                          "e_salt_max.")
m["equations"][0:0] = [
    {"lhs": "e_salt_solved", "rhs": faq(["k", "b", "s"], KBS, op("*", ix("x_salt", "k", "b", "s"),
                                                                 ix("e_salt_max", "k", "b", "s")))},
    {"lhs": {"op": "D", "args": ["e_salt"], "wrt": "t"}, "rhs": 0.0}]
p.write_text(json.dumps(doc, indent=1))

p = C / "couplings/eqatmchem_scm_aerosol.esm"
doc = json.loads(p.read_text())
c = doc["coupling"]
i = next(j for j, e in enumerate(c) if e.get("from") == "Eq.e_salt_max")
c.insert(i + 1, {"type": "variable_map", "from": "Mesa.x_salt", "to": "Eq.x_salt", "transform": "param_to_var"})
p.write_text(json.dumps(doc, indent=1))

# ------------------------------------------------------------------ the run configuration
p = C / "couplings" / CONFIG
run = json.loads(p.read_text())
run["operators"]["solid_salts"] = {"map": {"Mesa.e_salt": "Mesa.e_salt_solved"}}


def scale(n):
    if isinstance(n, list):
        [scale(x) for x in n]
    elif isinstance(n, dict):
        if "scale" in n:
            n["scale"] = {"Mesa.x_salt": SCALE}
        [scale(x) for x in n.values()]


def solves(n):
    if isinstance(n, dict):
        [solves(x) for x in n.values()]
    elif isinstance(n, list):
        for i in range(len(n) - 1, -1, -1):
            solves(n[i])
            if isinstance(n[i], dict) and n[i].get("solve") == "mesa":
                n[i]["unknowns"] = [x.replace("Mesa.e_salt", "Mesa.x_salt") for x in n[i]["unknowns"]]
                scale(n[i]["method"])
                n.insert(i + 1, {"id": "solid_salts_" + n[i]["id"], "map": "solid_salts"})


solves(run["schedule"])
p.write_text(json.dumps(run, indent=1))
