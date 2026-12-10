#!/usr/bin/env python3
"""Tests of the target check of tools/biology_claim.py (QA round, agent G): a certified claim must not only contain its
program's output, it must also establish the problem's machine-readable target (problems/<id>.json "target"), and a
problem without one is left for a maintainer (exit 3, verdict needs_review), never "reproducible".
Run: python3 -I tests/test_biology_target.py      No network; nothing is executed but biology_claim.py itself.
Every claim and output here is a clearly marked EXAMPLE, not a contribution."""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import biology_check  # noqa: E402
import biology_claim as pc  # noqa: E402

FAIL = 0


def ok(cond, name):
    global FAIL
    print(("ok   " if cond else "FAIL ") + name)
    FAIL += not cond


def problem(pid):
    return json.load(open(os.path.join(ROOT, "problems", f"{pid}.json"), encoding="utf-8"))


def cli(claim, output, prob):
    """Exit status and output of the real command line, as tools/biology_run.sh calls it."""
    with tempfile.TemporaryDirectory() as d:
        c, o, p = (os.path.join(d, n) for n in ("claim.json", "output.txt", "problem.json"))
        json.dump(claim, open(c, "w"))
        open(o, "w").write(output)
        args = [sys.executable, "-I", os.path.join(ROOT, "tools", "biology_claim.py"), c, o]
        if prob is not None:
            json.dump(prob, open(p, "w"))
            args.append(p)
        r = subprocess.run(args, capture_output=True, text=True)
        return r.returncode, r.stdout


KL = problem("klarner-constant-lattice-animals")
CP = problem("contact-process-z2-critical-rate-lower-bound")

# --- the hole agent D found: a trivial program whose output lies inside its own claim
TRIVIAL_CLAIM, TRIVIAL_OUT = {"interval": ["0", "1"]}, '["1/2", "1/2"]\n'
ok(pc.compare(TRIVIAL_CLAIM, TRIVIAL_OUT)[0], "EXAMPLE trivial: containment alone still holds (unchanged behaviour)")
rc, out = cli(TRIVIAL_CLAIM, TRIVIAL_OUT, None)
ok(rc == 0, "EXAMPLE trivial, no problem file: old two-argument call unchanged (exit 0)")
rc, out = cli(TRIVIAL_CLAIM, TRIVIAL_OUT, KL)
ok(rc == 1 and "contradicts the published rigorous bounds" in out, "EXAMPLE trivial on Klarner: refused, contradicts 4.00253 <= lambda")
rc, out = cli(TRIVIAL_CLAIM, TRIVIAL_OUT, CP)
ok(rc == 1 and "target not established" in out, "EXAMPLE trivial on contact process: refused, lo = 0 is not > 0.362")
rc, out = cli({"interval": ["1/2", "1/2"]}, TRIVIAL_OUT, CP)
ok(rc == 1 and "misses the range" in out, "EXAMPLE point 1/2 on contact process: beats 0.362 but excludes the numerics, refused")

# --- an honest case: an enclosure that improves a bound and agrees with everything known
HONEST_CLAIM, HONEST_OUT = {"interval": ["4.01", "4.5238"]}, 'progress...\n{"interval": ["4.0105", "4.5238"]}\n'
rc, out = cli(HONEST_CLAIM, HONEST_OUT, KL)
ok(rc == 0 and "target established: lower bound 401/100 > 400253/100000" in out, "EXAMPLE honest Klarner lower bound 4.01: accepted")
rc, out = cli({"interval": ["4.00253", "4.52"]}, '["4.00253", "4.51"]', KL)
ok(rc == 0 and "upper bound" in out, "EXAMPLE honest Klarner upper bound 4.52 < 4.5238: accepted")
rc, out = cli({"interval": ["4.00253", "4.5238"]}, '["4.00253", "4.5238"]', KL)
ok(rc == 1 and "target not established" in out, "EXAMPLE restating the known bounds: not an improvement, refused")
rc, out = cli({"interval": ["0.363", "0.42"]}, '["0.3631", "0.42"]', CP)
ok(rc == 0, "EXAMPLE honest contact-process bound 0.363 > 0.362 with unknown upper side: accepted")
rc, out = cli({"interval": ["4.01", "4.6"]}, '["4.01", "4.6"]', KL)
ok(rc == 0, "EXAMPLE enclosure meeting the known bounds partly: the lower improvement counts")

# --- the output still has to lie inside the claim first
rc, out = cli(HONEST_CLAIM, '["4.0", "4.5"]', KL)
ok(rc == 1 and out.startswith("not contained"), "EXAMPLE output outside the claim: refused before the target check")

# --- a certified problem without a machine-readable target: a maintainer decides (exit 3), never exit 0
NOTARGET = {k: v for k, v in problem("hodgkin-huxley-fold-of-cycles").items() if k != "target"}
rc, out = cli({"interval": ["6.26", "6.27"]}, '["6.2603", "6.2604"]', NOTARGET)
ok(rc == 3 and "needs review" in out, "EXAMPLE certified problem without target: exit 3 (needs_review), not reproducible")
rc, out = cli({"interval": ["6.26", "6.27"]}, '["6.2603", "6.2604"]', problem("transposition-diameter-s18"))
ok(rc == 3, "EXAMPLE another problem without target: exit 3")

# --- a reproducible-contract claim is not affected by the problem file
rc, out = cli({"result": 3, "tolerance": "1e-9"}, "3\n", {"id": "x", "verify": "reproducible"})
ok(rc == 0 and out.strip() == "reproduced", "EXAMPLE reproducible claim with a problem file: unchanged")

# --- the target format (tools/biology_check.py validates it in problems/*.json)
for bad, why in [({}, "empty"), ({"beat": {}}, "empty beat"), ({"known": ["1", "2"]}, "nothing to establish"),
                 ({"beat": {"lower": 0.3}}, "float"), ({"beat": {"lower": "1"}, "known": ["2", "1"]}, "known reversed"),
                 ({"beat": {"lower": "1"}, "estimate": ["5", "6"], "known": ["0", "2"]}, "estimate outside known"),
                 ({"beat": {"lower": "1"}, "extra": 1}, "unknown key")]:
    try:
        pc.parse_target(bad)
        ok(False, f"target refused: {why}")
    except pc.Refused:
        ok(True, f"target refused: {why}")
p = dict(KL)
p["target"] = {"beat": {"lower": 0.3}}
ok(any(e.startswith("target:") for e in biology_check.check(p, f"{p['id']}.json")), "biology_check refuses a bad target")
p = dict(problem("tanglegram-maximum-crossing-number"))
p["verify"], p["target"] = "certified", KL["target"]
ok(not any(e.startswith("target:") for e in biology_check.check(p, f"{p['id']}.json")), "biology_check accepts a good target")
for pid in ("klarner-constant-lattice-animals", "chvatal-sankoff-dna-alphabet", "contact-process-z2-critical-rate-lower-bound",
            "eden-fpp-time-constant-z2", "random-rna-max-base-pairs-constant"):
    ok(biology_check.check(problem(pid), f"{pid}.json") == [] and "target" in problem(pid), f"{pid}: has a valid target")

# --- the workflow passes the base branch's problem file and maps exit 3 to needs_review
wf = open(os.path.join(ROOT, ".github", "workflows", "check.yml"), encoding="utf-8").read()
ok('biology_run.sh "pr/$D" "base/problems/$ID.json"' in wf, "check.yml: the problem file comes from the base branch")
ok("3) VERDICT=needs_review;;" in wf, "check.yml: exit 3 is needs_review (never merged by automerge.yml)")
run = open(os.path.join(ROOT, "tools", "biology_run.sh"), encoding="utf-8").read()
ok('"$dir/claim.json" "$out" ${problem:+"$problem"}' in run, "biology_run.sh passes the problem file to biology_claim.py")

am = open(os.path.join(ROOT, ".github", "workflows", "automerge.yml"), encoding="utf-8").read()
ok("needs a maintainer: no machine-readable target for this problem" in am and '"verdict": "needs_review"' in am,
   "automerge.yml: a needs_review verdict gets its own status text, not 'not reproducible'")
print("FAILED" if FAIL else "all ok")
sys.exit(1 if FAIL else 0)
