"""Run the SDF mesher menagerie.

    python tools/sdf_menagerie                      # quick tier, every case
    python tools/sdf_menagerie --tier full --jobs 6
    python tools/sdf_menagerie --only fractal-subtract,thin
    python tools/sdf_menagerie --case menger-3,sphereflake-3
    python tools/sdf_menagerie --baseline build/menagerie-old/results.json
    python tools/sdf_menagerie --list

Writes ``build/menagerie/index.html`` (open it in a browser) and
``results.json``.  The exit status is 1 if any instance fails or errors.
See README.md beside this file.
"""

import argparse
import datetime
import json
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from sdf_menagerie import cases as registry  # noqa: E402
from sdf_menagerie import report, runner  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Mesh a menagerie of SDF parts every way and report.")
    p.add_argument("--tier", choices=["quick", "full"], default="quick")
    p.add_argument("--only", help="comma-separated categories")
    p.add_argument("--case", help="comma-separated case or instance names")
    p.add_argument("--jobs", type=int,
                   default=max(1, min(8, (os.cpu_count() or 2) // 2)))
    p.add_argument("--timeout", type=float, default=1800.0,
                   help="seconds per instance")
    p.add_argument("--out", default="build/menagerie")
    p.add_argument("--baseline", help="an earlier run's results.json")
    p.add_argument("--no-reference", action="store_true",
                   help="skip the finer reference mesh (and coverage)")
    p.add_argument("--no-identity", action="store_true",
                   help="skip the chunks-against-octree identity check")
    p.add_argument("--list", action="store_true")
    p.add_argument("--rejudge", action="store_true",
                   help="recompute checks and the report from the saved "
                        "results, without meshing")
    p.add_argument("--worker", help=argparse.SUPPRESS)
    a = p.parse_args(argv)

    if a.worker:
        return runner.worker_main(a.worker, a.tier, a.out,
                                  not a.no_reference, not a.no_identity)

    insts = registry.instances(a.tier)
    if a.only:
        cats = set(a.only.split(","))
        insts = [i for i in insts if i.case.category in cats]
    if a.case:
        want = set(a.case.split(","))
        insts = [i for i in insts if i.name in want or i.case.name in want]
    if a.list:
        for i in insts:
            e = i.case.expected()
            print(f"{i.name:36s} {i.case.category:17s} "
                  f"{i.kw!s:28s} "
                  + (f"{e.surfaces} surf genus {e.genus}" if e else ""))
        print(f"{len(insts)} instances")
        return 0
    if not insts:
        print("nothing to run", file=sys.stderr)
        return 2

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    started = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    try:
        git = subprocess.run(["git", "describe", "--always", "--dirty"],
                             capture_output=True, text=True).stdout.strip()
    except OSError:
        git = "?"
    t0 = time.perf_counter()
    if a.rejudge:
        records = []
        for i in insts:
            path = out / "results" / f"{runner._slug(i.name)}.json"
            if not path.exists():
                continue
            r = json.loads(path.read_text())
            if "modes" in r:
                # The case's claims come from the registry as it is now.
                c = i.case
                r.update(subcell=c.subcell, notes=c.notes,
                         volume_exact=c.volume,
                         expect=None if c.expected() is None
                         else vars(c.expected()))
                r["checks"] = runner.judge(r)
                r["status"] = runner._status(r["checks"])
                path.write_text(json.dumps(r, indent=1))
            records.append(r)
    else:
        records = runner.run_all([i.name for i in insts], a.tier, out,
                                 a.jobs, a.timeout, not a.no_reference,
                                 not a.no_identity)
    # The report covers every saved result of this tier, so a run of a
    # few cases updates their cards and keeps the rest.
    fresh = {r["name"]: r for r in records}
    merged = []
    for i in registry.instances(a.tier):
        if i.name in fresh:
            merged.append(fresh[i.name])
            continue
        path = out / "results" / f"{runner._slug(i.name)}.json"
        if path.exists():
            r = json.loads(path.read_text())
            if r.get("tier", a.tier) == a.tier:
                merged.append(r)
    regressions = []
    if a.baseline:
        regressions = report.compare(
            records, json.loads(Path(a.baseline).read_text()))
    meta = {"tier": a.tier, "started": started, "git": git,
            "seconds": time.perf_counter() - t0, "jobs": a.jobs,
            "baseline": a.baseline, "rejudged": a.rejudge}
    meta["run_now"] = len(records)
    index = report.write(out, merged, meta, regressions)
    counts = {}
    for r in records:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print(", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    for name, msg in regressions:
        print(f"REGRESSION {name}: {msg}")
    print(f"report: {index.resolve()}")
    bad = counts.get("fail", 0) + counts.get("error", 0) \
        + counts.get("timeout", 0)
    return 1 if bad or regressions else 0


if __name__ == "__main__":
    sys.exit(main())
