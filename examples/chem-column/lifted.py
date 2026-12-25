#!/usr/bin/env python3
"""The column lifted over a horizontal grid: one column is planned, and the run holds one per cell of (lon, lat).

  lifted.py case <couplings dir> <run>.run.json <NX>x<NY>...
      For each grid, writes lifted_<NX>x<NY>.esm, the column's model with every mount lifted over lon and lat, and
      lifted_<NX>x<NY>.run.json, its run config with "lifts": "recorded". Two files belong to all of them:
      aerosol.esm, the model Aerosol in a file of its own, because a model written inline cannot be lifted, and
      lifted_alone.*, the same model with no lift.
  lifted.py measure <run_plan> <plans dir> <requests.jsonl> <out dir> <NX>x<NY>...
      Runs <plans dir>/lifted_<NX>x<NY> and, for each of its columns, <plans dir>/lifted_alone. Every column is
      different: column c starts from line c (mod the number of lines) of the requests (bench.py requests), with its
      scalar anthropogenic emissions times 1 + c/1024. Reports how many values differ from the columns run alone, bit by
      bit, the memory, and the time and instructions per column and step of the steps after a process's first, in
      LIFT_ROUNDS rounds (default 3) taken in turn on one thread. Writes lifted.txt and lifted.json.
"""
import json
import os
import signal
import statistics
import struct
import subprocess
import sys
import time
from pathlib import Path

LIFT = ("lon", "lat")


def extents(grid):
    return tuple(int(n) for n in grid.split("x"))


def case(couplings, run, grids):
    c = Path(couplings)
    config = json.loads((c / run).read_text())
    model = json.loads((c / config["model"]).read_text())
    own = {k: model[k] for k in ("esm", "metaparameters", "index_sets")}
    own["metadata"] = {"name": "Aerosol"}
    own["models"] = {"Aerosol": model["models"]["Aerosol"]}
    (c / "aerosol.esm").write_text(json.dumps(own))
    model["models"]["Aerosol"] = {"ref": "./aerosol.esm", "model": "Aerosol",
                                  "bindings": {k: k for k in model["metaparameters"]}}
    for name in ["alone", *grids]:
        m, r = json.loads(json.dumps(model)), dict(config)
        r["model"] = f"lifted_{name}.esm"
        if name != "alone":
            for axis, n in zip(LIFT, extents(name)):
                m["index_sets"][axis] = {"kind": "interval", "size": n}
            for kind in ("models", "reaction_systems"):
                for mount in m[kind].values():
                    mount["lift_over"] = list(LIFT)
            r["esm_integrator"] = "0.2.0"
            r["lifts"] = "recorded"
        (c / r["model"]).write_text(json.dumps(m))
        (c / f"lifted_{name}.run.json").write_text(json.dumps(r))


class Runner:
    """One `run_plan --serve` process on one thread."""

    def __init__(self, run_plan, plan, arrays, log):
        self.log = Path(log)
        self.proc = subprocess.Popen(
            [run_plan, "--threads", "1", "--serve", "--array-parameters", ",".join(arrays), str(plan)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=open(log, "w"), text=True)

    def run(self, requests):
        seconds = 0.0
        for r in requests:
            self.proc.stdin.write(json.dumps(r) + "\n")
            self.proc.stdin.flush()
            line = self.proc.stdout.readline()
            if not line:
                raise SystemExit(f"run_plan --serve ended ({self.proc.wait()}), see {self.log}")
            a = json.loads(line)
            if not a["ok"]:
                raise SystemExit(f"run_plan --serve: {a['error']}")
            seconds += a["seconds"]
        return seconds

    def counted(self, requests, out):
        """Seconds and, where `perf` can count them, instructions."""
        try:
            perf = subprocess.Popen(["perf", "stat", "-x,", "-e", "instructions:u", "-o", str(out), "-p", str(self.proc.pid)])
            time.sleep(0.5)
        except FileNotFoundError:
            return self.run(requests), None
        seconds = self.run(requests)
        perf.send_signal(signal.SIGINT)
        perf.wait()
        n = [line.split(",")[0] for line in Path(out).read_text().splitlines() if "instructions" in line]
        return seconds, int(n[0]) if n and n[0].isdigit() else None

    def resident(self):
        line = next(x for x in open(f"/proc/{self.proc.pid}/status") if x.startswith("VmRSS"))
        return int(line.split()[1]) * 1024 / 1e6

    def close(self):
        self.proc.stdin.close()
        self.proc.wait()


def column(requests, c):
    values = dict(requests[c % len(requests)])
    for k, x in values.items():
        if k.startswith("Anthro.E_") and not isinstance(x, list):
            values[k] = x * (1 + c / 1024)
    return values


def different(alone, lifted):
    """Values, and those whose bits differ. A lifted field is stored column-major with the lift axes first."""
    bits = struct.Struct("<d").pack
    n, total, diff = len(alone), 0, 0
    for c, a in enumerate(alone):
        assert a["t"] == lifted["t"] and a["states"].keys() == lifted["states"].keys()
        for state, rows in a["states"].items():
            for row, field in zip(rows, lifted["states"][state], strict=True):
                assert len(field) == n * len(row), state
                total += len(row)
                diff += sum(bits(field[e * n + c]) != bits(x) for e, x in enumerate(row))
    return total, diff


def measure(run_plan, plans, requests, out, grids):
    plans, out = Path(plans), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rounds = int(os.environ.get("LIFT_ROUNDS", "3"))
    requests = [json.loads(line)["values"] for line in Path(requests).read_text().splitlines()]
    sizes = {g: extents(g)[0] * extents(g)[1] for g in grids}
    columns = [column(requests, c) for c in range(max(sizes.values()))]
    operators = json.loads((plans / "lifted_alone/plan.json").read_text())["operators"]
    written = set().union(*(o.get("writes", []) for o in operators.values()))
    arrays = sorted(k for k, v in columns[0].items() if isinstance(v, list) and k not in written)

    def start(name, asks):
        r = Runner(run_plan, plans / f"lifted_{name}", arrays, out / f"{name}.log")
        r.run(asks)
        return r, r.resident()

    one, memory = start("alone", [{"values": v, "json": str(out / f"alone_{c}.json")} for c, v in enumerate(columns)])
    states = [json.loads((out / f"alone_{c}.json").read_text()) for c in range(len(columns))]
    result = {"alone": {"columns": 1, "resident_mb": memory}}
    lifted = {}
    for g, n in sizes.items():
        path = out / f"{g}.json"
        lifted[g], memory = start(g, [{"cells": columns[:n], "json": str(path)}])
        total, diff = different(states[:n], json.loads(path.read_text()))
        result[g] = {"columns": n, "resident_mb": memory, "values": total, "different": diff, "rounds": []}
    for i in range(rounds):
        for g in (grids if i % 2 == 0 else grids[::-1]):
            n = sizes[g]
            pair = {"lifted": lifted[g].counted([{"cells": columns[:n]}], out / "perf"),
                    "alone": one.counted([{"values": v} for v in columns[:n]], out / "perf")}
            result[g]["rounds"].append({k: {"ms": s / n * 1e3, "instructions": c and c / n} for k, (s, c) in pair.items()})
    for r in (one, *lifted.values()):
        r.close()
    (out / "lifted.json").write_text(json.dumps(result, indent=1))

    def middle(g, arm, key):
        x = [r[arm][key] for r in result[g]["rounds"]]
        return None if None in x else statistics.median(x)

    lines = ["| Columns | Values that differ | Resident memory, MB | ms per column and step: lifted / alone "
             "| Million instructions: lifted / alone |", "|---|---|---|---|---|"]
    for g in grids:
        r = result[g]
        count = [middle(g, a, "instructions") for a in ("lifted", "alone")]
        lines.append(f"| {r['columns']} ({g}) | {r['different']} of {r['values']} | {r['resident_mb']:.0f} "
                     f"| {middle(g, 'lifted', 'ms'):.0f} / {middle(g, 'alone', 'ms'):.0f} | "
                     + (" / ".join(f"{x / 1e6:.0f}" for x in count) if all(count) else "not counted") + " |")
    lines.append(f"\nThe column alone: {result['alone']['resident_mb']:.0f} MB. Medians of {rounds} rounds, one thread.")
    (out / "lifted.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    if any(r.get("different") for r in result.values()):
        raise SystemExit("a lifted column differs from the column alone")


if __name__ == "__main__":
    if len(sys.argv) >= 5 and sys.argv[1] == "case":
        case(sys.argv[2], sys.argv[3], sys.argv[4:])
    elif len(sys.argv) >= 7 and sys.argv[1] == "measure":
        measure(*sys.argv[2:6], sys.argv[6:])
    else:
        raise SystemExit(__doc__)
