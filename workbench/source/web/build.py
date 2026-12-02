"""Rebuild the single-file browser app and the embedded native comparison engine."""
import argparse
import json
from pathlib import Path
import re

web = Path(__file__).resolve().parent
package = web.parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("html", nargs="?", type=Path, default=package / "Central-Binomial-Endpoint-Workbench-Extended.html")
parser.add_argument("bridge", nargs="?", type=Path, default=web.parent / "compare_engine.js")
args = parser.parse_args()
def module(name):
    return (web / (name + ".js")).read_text(encoding="utf-8").rstrip() + "\n"
def embed(name, data):
    return "const " + name + " = " + json.dumps(data, ensure_ascii=False).replace("<", "\\u003c") + ";\n"
bib = {}
for entry in re.split(r"(?m)(?=^@)", (web / "sources.bib").read_text(encoding="utf-8")):
    if entry.strip():
        key = re.match(r"@\w+\{([^,]+),", entry).group(1)
        if key in bib:
            raise ValueError(f"Duplicate citation {key}")
        bib[key] = entry.strip()
cards = []
for key in ["vandiver-quarter-theorem-3-2", "sun-half-euler-signs", "14-bauer-full-half-tail-p8",
            "04-kilbourn-hecke-p3","11-kilbourn-trace-next-digit-p4","12-kilbourn-unit-root-next-digit-p4"]:
    data = json.loads((package / "experiments" / (key + ".json")).read_text(encoding="utf-8"))
    cfg, meta = data["setup"], data["experiment"]
    cards.append(dict(id=key, config=cfg, title=cfg["title"], detail=cfg["detail"], citation=meta["literature"],
                      url=meta["sources"][0], provenance=meta))
shared = "\n".join(module(n) for n in ["engine","modular-forms","lifts","lab","experiments"])
modules = [shared] + [module(n) for n in ["research","lattice","discovery","audit","results","timing","workspace","chance","analysis-view"]]
modules += [embed("bibliography", bib), embed("studyPresets", cards), module("report"), module("modular-view"), module("ui")]
script = "\n".join(modules)
assert "</script" not in script.lower()
shell = (web / "shell.html").read_text(encoding="utf-8")
args.html.write_text(shell.replace("<!-- WORKBENCH_SCRIPT -->","<script>\n" + script + "</script>"),encoding="utf-8")
args.bridge.write_text(shared + "\n" + module("headless"), encoding="utf-8")
