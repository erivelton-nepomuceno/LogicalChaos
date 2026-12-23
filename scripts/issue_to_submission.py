#!/usr/bin/env python3
"""Turn a 'Submit a chaotic system' issue body into submissions/<id>/system.yaml."""
import os, re, sys, pathlib, yaml

body = os.environ["ISSUE_BODY"]
num = os.environ["ISSUE_NUMBER"]
login = os.environ.get("ISSUE_USER", "")

def section(title):
    m = re.search(r"### " + re.escape(title) + r"\s*\n(.*?)(?=\n### |\Z)", body, re.S)
    if not m:
        return ""
    t = m.group(1).strip()
    t = re.sub(r"^```\w*\n|\n```$", "", t).strip()
    return "" if t == "_No response_" else t

name = section("System name")
spec = {"name": name, "equations": section("Equations") + "\n",
        "author": section("Author and affiliation (optional)") or f"@{login}",
        "submitted_via": f"issue #{num}"}
ref = section("Reference / DOI (optional)")
if ref:
    spec["reference"] = ref
opts = section("Advanced settings (optional)")
if opts:
    extra = yaml.safe_load(opts) or {}
    if not isinstance(extra, dict):
        sys.exit("Advanced settings must be key: value lines")
    allowed = {"initial", "word_bits", "frac_bits", "dt", "bound", "test_steps", "params", "family", "description"}
    spec.update({k: v for k, v in extra.items() if k in allowed})
sid = (re.sub(r"[^a-z0-9]+", "-", name.lower()).strip("-")[:40] or "system") + f"-{num}"
d = pathlib.Path("submissions") / sid
d.mkdir(parents=True, exist_ok=True)
(d / "system.yaml").write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True))
net = section("Your own gate netlist (optional)")
if net:
    (d / ("net.blif" if net.lstrip().startswith(".model") else "net.v")).write_text(net + "\n")
print(sid)
