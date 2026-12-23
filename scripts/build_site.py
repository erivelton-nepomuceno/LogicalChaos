#!/usr/bin/env python3
"""Collect passed results into docs/data/systems.json for the dashboard.
Adds a short float orbit (x vs y, or x_n vs x_n+1) for each attractor plot."""
import json, math, pathlib, datetime
import evaluate as E

ROOT = E.ROOT


def orbit_sample(sub, pts=1500):
    spec, params, trees = E.load(ROOT / "submissions" / sub / "system.yaml")
    step = E.make_step(spec, params, trees)
    x = [float(v) for v in spec["initial"]]
    stride = 1 if spec["kind"] == "map" else 8
    for _ in range(2000):
        x = step(x)
    out = []
    while len(out) < pts:
        prev = x
        for _ in range(stride):
            x = step(x)
        if len(x) == 1:
            out.append([round(prev[0], 5), round(x[0], 5)])
        else:
            j = 2 if len(x) > 2 and spec["kind"] == "flow" else 1
            out.append([round(x[0], 5), round(x[j], 5)])
    return out


def main():
    rows = []
    for f in sorted((ROOT / "results").glob("*.json")):
        r = json.loads(f.read_text())
        if r["status"] != "passed":
            continue
        r["orbit"] = orbit_sample(r["id"])
        rows.append(r)
    rows.sort(key=lambda r: r["gates_per_bit"])
    out = ROOT / "docs" / "data"; out.mkdir(parents=True, exist_ok=True)
    (out / "systems.json").write_text(json.dumps({
        "generated": datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M UTC"),
        "systems": rows}, separators=(",", ":")))
    print(f"wrote {len(rows)} systems")


if __name__ == "__main__":
    main()
