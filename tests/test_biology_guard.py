#!/usr/bin/env python3
"""tools/guard.py static checks (--static-only, no Lean). The denylist must catch every elaboration-time escape hatch:
guard.py is the only gate for a Lean proof that auto-merges to main, so code that runs at elaboration could print a
forged axiom report and exit before the real audit. Regression for `by_elab`, which the `elab` entry does not catch.
No network; writes only in a temp dir. Run: python3 -I tests/test_biology_guard.py"""
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
GUARD = os.path.join(ROOT, "tools", "guard.py")
FAIL = 0


def ok(cond, name):
    global FAIL
    print(("ok   " if cond else "FAIL ") + name)
    FAIL += not cond


def guard_static(pid, body, add_import=True):
    """Run guard.py --static-only on proofs/<pid>.lean holding `body`, in a throw-away root. Returns the verdict dict.
    The statement's import is put first unless add_import is False (a proof must import its statement)."""
    if add_import:
        body = "import Statements.\u00ab%s\u00bb\n" % pid + body
    with tempfile.TemporaryDirectory() as d:
        for sub in ("problems", "Statements", "proofs"):
            os.makedirs(os.path.join(d, sub))
        open(os.path.join(d, "problems", f"{pid}.json"), "w").write("{}")
        open(os.path.join(d, "Statements", f"{pid}.lean"), "w").write("def s := True\n")
        open(os.path.join(d, "proofs", f"{pid}.lean"), "w").write(body)
        r = subprocess.run([sys.executable, "-I", GUARD, "--static-only", "--root", d, f"proofs/{pid}.lean"],
                           capture_output=True, text=True)
        return json.loads(r.stdout)


PID = "ell-graph-suppressors-moran-bd"

v = guard_static(PID, "theorem demo : True := by trivial\n")
ok(v["verdict"] == "accepted", "a plain proof passes the static checks")

# the demonstrated gap: by_elab runs TermElabM/IO at elaboration; `elab` does not catch it (the leading `by_`)
for body in ("def demo : Nat := by_elab pure 1\n",
             "theorem demo : True := by_elab do pure ()\n",
             "def demo := by_elab\n  pure 1\n"):
    v = guard_static(PID, body)
    ok(v["verdict"] == "rejected" and "by_elab" in v["reason"], f"by_elab is refused ({body.splitlines()[0]!r})")

# the other elaboration-time doors are still refused
for w, body in [("run_cmd", "run_cmd pure ()\n"), ("elab", "elab \"x\" : term => pure default\n"),
                ("macro", "macro \"x\" : term => pure default\n"), ("#eval", "#eval 1\n"),
                ("native_decide", "theorem demo : True := by native_decide\n")]:
    v = guard_static(PID, body)
    ok(v["verdict"] == "rejected", f"{w} is refused")

# no false positive on identifiers that merely contain the substring, or on the tactic by_cases
for body in ("theorem demo (h : True) : True := by by_cases hp : True <;> trivial\n",
             "def elaborate := 1\nabbrev x := elaborate\ntheorem demo : True := trivial\n"):
    v = guard_static(PID, body)
    ok(v["verdict"] == "accepted", f"no false positive ({body.splitlines()[0]!r})")

print()

def guard_static_statement(pid, body):
    """guard.py --static-only on Statements/<pid>.lean holding `body`."""
    with tempfile.TemporaryDirectory() as d:
        for sub in ("problems", "Statements"):
            os.makedirs(os.path.join(d, sub))
        open(os.path.join(d, "problems", f"{pid}.json"), "w").write("{}")
        open(os.path.join(d, "Statements", f"{pid}.lean"), "w").write(body)
        r = subprocess.run([sys.executable, "-I", GUARD, "--static-only", "--root", d, f"Statements/{pid}.lean"],
                           capture_output=True, text=True)
        return json.loads(r.stdout)


# Round 2 (9 Dec): code registered through an attribute runs at elaboration and can forge the axiom report (it can read
# this file, the secret marker included, and log at the audit's position, or replace the #print axioms elaborator).
# The lexer must also read «...» identifiers and raw strings as Lean does, and string interpolation hides terms.
for name, body in [
    ("@[command_elab]", "import Mathlib\nopen Lean Elab Command in\n@[command_elab Lean.Parser.Command.printAxioms] def f : CommandElab := fun _ => pure ()\n"),
    ("@[tactic]", "@[tactic Lean.Parser.Tactic.decide] def t := 1\n"),
    ("@[term_elab]", "@[term_elab x] def t := 1\n"),
    ("@[delab]", "@[delab app.sorryAx] def t := 1\n"),
    ("@[simp, norm_num]", "@[simp, norm_num x] def t := 1\n"),
    ("@[aesop]", "@[aesop safe tactic] def t := 1\n"),
    ("@[env_linter]", "@[env_linter] def t := 1\n"),
    ("attribute [command_elab]", "def f := 1\nattribute [command_elab Lean.Parser.Command.printAxioms] f\n"),
    ("attribute [local tactic]", "def f := 1\nattribute [local tactic x] f\n"),
    ("sorryAx", "theorem demo : False := sorryAx _ false\n"),
    ("«/-» desync", "def \u00ab/-\u00bb := 1\nelab x : term => pure default\ndef \u00ab-/\u00bb := 2\n"),
    ("«--» desync", "def \u00ab--\u00bb := 1 elab\n"),
    ("raw string desync", 'def a := r#"""#\nelab x : term => pure default\ndef b := r#"""#\n'),
    ("interpolated by_elab", 'def demo : String := s!"{toString (by_elab pure (Lean.mkNatLit 1) : Nat)}"\n'),
    ("plain string in a proof", 'def demo : String := "x"\n'),
    ("IO", "def hello : IO Unit := pure ()\n"),
    ("MetaM", "def m : Lean.Meta.MetaM Unit := pure ()\n"),
    ("Lean.Elab", "open Lean.Elab.Command\n"),
    ("unterminated «", "def \u00abx := 1\n"),
    ("open Lean Elab, unprefixed meta", "open Lean Elab Tactic in\ndef foo := do let g \u2190 getMainGoal; g.admit\n"),
    ("aesop tactic rule on a meta def", "open Lean in\ndef foo := modifyEnv id\ntheorem demo : True := by aesop (add safe tactic foo)\n"),
    ("double-backtick name", "def k := ``printAxioms\n"),
    ("unif_hint", "unif_hint (x : Nat) where x =?= 0 |- x + 0 =?= x\n"),
    ("public import", "module\npublic import Mathlib\ntheorem demo : True := trivial\n"),
    ("two modules on one import line", "import Mathlib Foo\ntheorem demo : True := trivial\n"),
    ("import runtime", "import runtime Foo\n"),
    ("syntax quotation", "def q := `(tactic| rfl)\n"),
    ("Mathlib meta namespace", "open Mathlib.Meta.NormNum in\ntheorem demo : True := trivial\n"),
    ("\u00abLean\u00bb", "open \u00abLean\u00bb in\ntheorem demo : True := trivial\n"),
    ("variable [Fact False] left open", "variable [h : Fact False]\ntheorem demo : 1 = 2 := h.out.elim\n"),
    ("section variable", "section\nvariable {n : Nat}\ntheorem demo : n = n := rfl\nend\n"),
    ("include", "include h\n"),
    ("omit", "omit h in\ntheorem demo : True := trivial\n"),
]:
    v = guard_static(PID, body)
    ok(v["verdict"] == "rejected", f"round 2: {name} is refused ({v['reason'][:70]})")

for name, body in [
    ("@[simp]", "@[simp] theorem demo : True := trivial\n"),
    ("@[simp high, reducible]", "@[simp high, reducible] def demo := 1\n"),
    ("attribute [local simp]", "theorem t : True := trivial\nattribute [local simp] t\nattribute [-simp] t\n"),
    ("«odd name»", "theorem \u00abodd name\u00bb : True := trivial\n"),
    ("char literal", "def c : Char := 'a'\ndef d : Char := '\\''\n"),
    ("primed identifiers", "theorem demo (h' : True) : True := h'\n"),
    ("comment with quotes and elab", "-- \"elab\" in a comment\n/- r#\"x\"# -/\ntheorem demo : True := trivial\n"),
    ("lemma named partial_sum", "theorem partial_sum_ok : True := trivial\n"),
    ("Mathlib imports, Lean_style names", "import Mathlib.Data.Nat.Basic\nimport Mathlib\ntheorem Lean_style : True := trivial\n"),
    ("names containing variable", "theorem variable_free (x : Nat) : x = x := rfl\ndef h.variable := 1\n"),
]:
    v = guard_static(PID, body)
    ok(v["verdict"] == "accepted", f"round 2: no false positive on {name} ({v['reason'][:70]})")

# Round 3 (9 Dec): a proof that does not import its statement can declare a `Bio.<ident>.statement` of its own, and the
# appended audit (which names `_root_.Bio.<ident>.statement`) checked the proof against that one. Demonstrated with Lean:
# `namespace Bio.x / theorem statement : True := trivial / theorem proof : True := trivial` was accepted.
IDENT = PID.replace("-", "_")
FORGED = "namespace Bio.%s\ntheorem statement : True := trivial\ntheorem proof : True := trivial\nend Bio.%s\n" % (IDENT, IDENT)
v = guard_static(PID, FORGED, add_import=False)
ok(v["verdict"] == "rejected" and "must import its statement" in v["reason"], "round 3: a proof without its statement's import is refused")
v = guard_static(PID, "import Mathlib\n" + FORGED, add_import=False)
ok(v["verdict"] == "rejected", "round 3: importing only Mathlib is not enough")
v = guard_static(PID, "import Statements.%s\n" % IDENT + FORGED, add_import=False)
ok(v["verdict"] == "rejected", "round 3: Statements.<ident> (another module) is not the statement's import")
v = guard_static(PID, "import Mathlib\nimport Statements.\u00ab%s\u00bb\ntheorem demo : True := trivial\n" % PID, add_import=False)
ok(v["verdict"] == "accepted", "round 3: Mathlib then the statement's import is accepted")
v = guard_static("plainid", "import Statements.plainid\ntheorem demo : True := trivial\n", add_import=False)
ok(v["verdict"] == "accepted", "round 3: an id with no hyphen may be imported without guillemets")
src = open(GUARD, encoding="utf-8").read()
ok(":= @_root_.Bio.{i}.proof" in src, "round 3: the appended example names the proof with @ (no instance filled from this file)")

SID = PID
v = guard_static_statement(SID, 'namespace Bio.x\ntheorem statement : "a" = "a" := sorry\nend Bio.x\n')
ok(v["verdict"] == "accepted", f"round 2: a statement may hold a plain string ({v['reason'][:70]})")
v = guard_static_statement(SID, 'namespace Bio.x\ndef s : String := s!"{by_elab pure default}"\ntheorem statement : True := sorry\nend Bio.x\n')
ok(v["verdict"] == "rejected", "round 2: a statement may not interpolate a string")
v = guard_static_statement(SID, 'variable (n : Nat)\ntheorem statement : n = n := sorry\n')
ok(v["verdict"] == "accepted", "round 2: a statement may use section variables (they do not cross an import)")
v = guard_static_statement(SID, '@[command_elab x] def f := 1\ntheorem statement : True := sorry\n')
ok(v["verdict"] == "rejected", "round 2: a statement may not register an elaborator either")

# Round 5 (QA, 10 Dec): words hidden behind a token Lean ends where Python's \w does not. Lean reads the longest token,
# so `ᵀ`, `+ᵥ`, `ℝ≥0` (Mathlib notations ending in a "word" character), a number or an identifier can sit right before a
# banned word: `(M)ᵀ#eval go`, `() +ᵥIO.println`, `x#print`, `0axiom`. A proof built this way forged the audit end to end
# (a hidden #eval printed a fake marker and a clean axiom report, then exited 0) against a false statement.
FORGE = ("open Matrix\ninstance passT {W : Type} : HVAdd PUnit W W := ⟨fun _ w => w⟩\n"
         "def rd := () +ᵥIO.FS.readFile\ndef zz := (1 : Matrix PUnit PUnit ℕ)ᵀ#eval rd\n")
for name, body in [
        ("the round 5 forge (hidden #eval and IO)", FORGE),
        ("#eval after a postfix token", "def zz := (1 : Matrix PUnit PUnit ℕ)ᵀ#eval 1\n"),
        ("IO after an infix token ending in a subscript", "def p := () +ᵥIO.println\n"),
        ("#print right after an identifier", "def x : Nat := 1\ndef a : Nat := x#print a\n"),
        ("axiom right after a number", "def b : Nat := 0axiom zz : False\n"),
        ("sorry after a token ending in a digit", "def q := ℝ≥0sorry\n"),
        ("sorry before a superscript", "theorem t : True := sorry²\n"),
        ("Lean after a postfix token", "def m := (1 : Matrix Unit Unit ℕ)ᵀLean.Elab.Command.elabCommand\n"),
        ("set_option after a postfix token", "def m := (1 : Matrix Unit Unit ℕ)ᵀset_option debug.skipKernelTC true\n"),
        ("attribute after a postfix token", "def m := (1 : Matrix Unit Unit ℕ)ᵀattribute [command_elab x] y\n"),
        ("variable after a postfix token", "def m := (1 : Matrix Unit Unit ℕ)ᵀvariable [h : Fact False]\n"),
        ("run_cmd after a token ending in a prime", "def s := ∑' i : Fin 0, (i : ℕ)run_cmd pure ()\n"),
        ("notation3", "notation3 x => x\n")]:
    v = guard_static(PID, body)
    ok(v["verdict"] == "rejected", f"round 5: {name} is refused ({v['reason'][:60]})")
# the comment/string reader: `'"'` after a token ending in a letter-like character is a char literal for Lean, not a prime
# and a string (code up to the next quote was blanked here, and a statement ran a hidden #eval through `lake build`)
v = guard_static_statement(PID, "open Matrix\ninstance passT {W : Type} : HVAdd PUnit W W := \u27e8fun _ w => w\u27e9\n"
                                "def c := () +\u1d65'\"'\n#eval 1\ndef d := '\"'\ntheorem statement : True := sorry\n")
ok(v["verdict"] == "rejected", f"round 5: a char literal '\"' after a token is not read as a string ({v['reason'][:60]})")
v = guard_static_statement(PID, "def d : Char := '\"'\ntheorem statement : True := sorry\n")
ok(v["verdict"] == "accepted", f"round 5: a plain char literal '\"' is still fine ({v['reason'][:60]})")
v = guard_static_statement(PID, 'def e := 0r"\\"\n#eval 1\ndef d := "\ntheorem statement : True := sorry\n')
ok(v["verdict"] == "rejected", f"round 5: r\"...\" after a number is not read as a name then a plain string ({v['reason'][:60]})")
v = guard_static_statement(PID, 'def s : String := "hour" ++ r"raw\\"\ntheorem statement : True := sorry\n')
ok(v["verdict"] == "accepted", f"round 5: plain and raw strings are still fine ({v['reason'][:60]})")
v = guard_static_statement(PID, "def a := \u2211'\"' -- \"\n#eval 1\ndef d := \"\ntheorem statement : True := sorry\n")
ok(v["verdict"] == "rejected", f"round 5: '\"' after a token ending in a prime (\u2211') is refused ({v['reason'][:60]})")
v = guard_static_statement(PID, "def l : List Char := ['\"', '\\\"']\ndef c : Char := ('\"')\ntheorem statement : True := sorry\n")
ok(v["verdict"] == "accepted", f"round 5: quote char literals after a space or an opening are fine ({v['reason'][:60]})")
# ... and names that merely contain a banned word are still fine
v = guard_static(PID, "theorem Foo.prefix_x : True := trivial\ntheorem hsorryless : True := trivial\n"
                      "theorem a.b.notation_c : True := trivial\nexample : (2:ℕ) + 2 = 4 := by norm_num\n")
ok(v["verdict"] == "accepted", f"round 5: names containing a banned word are not refused ({v['reason'][:60]})")

print("all passed (0 failures)" if not FAIL else f"FAILED ({FAIL} failures)")
sys.exit(1 if FAIL else 0)
