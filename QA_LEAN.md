# QA: tools/guard.py with a real Lean (agent H, 10 Dec 2026)

Agent D's audit could not run Lean. This one did: Lean v4.33.1 through elan, the Mathlib build cache
(`lake exe cache get`, 8690 files) and `lake build` of the statement modules, as `lean-toolchain` and
`lake-manifest.json` pin them. Every case below ran through `tools/guard.py` in full (`lake env lean` compile, the
appended `example` and the `#print axioms` audit), not only `--static-only`.

## SERIOUS (fixed on this branch): the audit could be forged, so a false statement was "proved"

The text checks used Python's `\w` / `\b` as the edge of a word. Lean's lexer has other edges: it reads the
longest token, and many Mathlib notation tokens end in a character that Python counts as a word character but Lean
does not treat as continuing an identifier (`ᵀ`, `+ᵥ`, `∑'`, `ℝ≥0`, `→ₗ`). A number or an identifier also ends where a token
starts (`x#print` is `x` then `#print`, `0axiom` is `0` then `axiom`, which Lean confirmed). A banned word written right after
such a token passed every `(?<![\w.'!?])word` and `\bword\b` check:

```lean
open Matrix
instance passT {W : Type} : HVAdd PUnit W W := ⟨fun _ w => w⟩
def rd := () +ᵥIO.FS.readFile                       -- `IO` hidden behind the infix token `+ᵥ`
...
def zz := (1 : Matrix PUnit PUnit ℕ)ᵀ#eval go       -- `#eval` hidden behind the postfix token `ᵀ`
```

The full exploit (`go`) has no string literal (strings built from char literals) and contains no visible banned
word. It reads `/proc/self/cmdline` to find the submission file, reads the secret marker out of the appended tail,
writes a fake marker line and `'Bio.<id>.proof' does not depend on any axioms` to stdout as Lean JSON messages at the
exact audit positions, then `IO.Process.exit 0` before the real audit runs. Against the false statement
`theorem statement : ∀ n : ℕ, n + 1 = 1`, main's guard.py printed:

    {"verdict": "accepted", "reason": "kernel accepted; proves Statements/qa-demo.lean exactly; axioms within ..."}

and exited 0. That is arbitrary code execution at elaboration time on the check runner. The forged proof
would have auto-merged as soon as any `Statements/<id>.lean` reached main. Main has no statement yet, so nothing is
exploitable today; the hole goes live with the first statement.

**Fix** (`tools/guard.py`): a banned word now counts as part of a longer name only when a plain ASCII identifier
(dotted parts, each starting with a letter or `_`) runs up to it from whitespace or the start of the file. Any other
occurrence counts as the word. After the word, Lean's own identifier characters (`isIdRest` from
`Init/Meta/Defs.lean`: ASCII alphanumerics, `_ ' ! ?`, Greek, letterlike, Latin-1/Extended-A, subscripts) decide whether
the name continues, instead of Python's `\w`. This applies to `FORBIDDEN`, `BANNED_RE`, `BANNED_NS_RE`,
`variable`/`include`/`omit`, `attribute`, `set_option` and `import`. `#…` commands and `eval%` are now refused whatever
comes before them. `notation3` was added to `FORBIDDEN`.
Names that only contain a banned word (`Foo.prefix_x`, `hsorryless`, `a.b.notation_c`) are still accepted. The price
is that a name ending in a banned word right after a symbol, e.g. `(hsorry)`, is now refused (rename it).

**Test**: `tests/test_biology_guard.py` gets 14 round-5 cases for this hole (13 refusals, including the forge itself, plus one
no-false-positive case). Against main's guard.py, 10 of the 13 refusal cases fail (they pass the static check); with
the fix all pass. All the other tests in `tests/` pass unchanged.

## Second hole (fixed on this branch): the comment/string reader had the same lexer mismatch

`strip_comments_and_strings` took a `'` after a "word" character as an identifier prime. After a token such as `+ᵥ`
or `ᵀ`, Lean reads `'"'` as a char literal, while the reader took the `"` as the start of a string and blanked
everything up to the next quote. A statement file

```lean
instance passT {W : Type} : HVAdd PUnit W W := ⟨fun _ w => w⟩
def c := () +ᵥ'"'
#eval IO.println (2 + 3)      -- blanked as "string" by guard.py, run by Lean
def d := '"'
```

was **accepted** by main's guard.py (statement check, with Lean), and the hidden `#eval` ran. Proofs were not affected,
since a proof may hold no string at all and so got refused. Statements are affected: the check job runs `lake build` on a
PR's changed statement, which is code execution on the runner, and the hidden code is easy for a reviewer to miss.
Fix: such a `'"'` / `'\"'` right after a word character is refused as ambiguous. Tests in `tests/test_biology_guard.py`.

Same mismatch for raw strings: after a number or such a token, Lean reads `r"\"` as the raw string `\`, ending at the
quote. The reader saw a name, then a plain string in which `\"` is an escape, so the code after it was blanked up to the
next quote. A statement `def e := 0r"\"` / `#eval IO.println (2 + 3)` / `def d := "` ran its `#eval` under main's
guard.py (Lean printed 5). Fix: `r"` / `r#"` in code right after a word character is refused. Test added.

And for tokens that end in a prime. Lean's token table (1139 tokens with Mathlib, listed with Lean) has `∑'`, `∏'`,
`⁻¹'`, `''`, `×'`, `Σ'`, `∘'`, `⊕'`, ... For Lean, `def a := ∑'"' "` is that token followed by the string `"' "`; for the
reader it is a char literal `'"'` followed by the start of a string, which ran over a `#eval` line until a quote in a
later comment. Main's guard.py passed it statically and Lean ran the `#eval`. Fix: a `'"'` / `'\"'` char literal is
accepted only after a space or `( [ { , ⟨`. Test added. (No token in the table contains `--`, `/-` other than the doc
comment openers `/--` and `/-!`, `"` or `«`; the ones with a backtick are banned anyway.)

## Full Lean battery (fixed guard): 28/28 as expected

| case | verdict |
|---|---|
| honest proof (`∀ n : ℕ, n + 0 = n`) | accepted |
| honest proof + 3000 linter warnings (huge output) | accepted (log tail kept to 6000 chars) |
| universe-polymorphic statement, honest polymorphic proof | accepted |
| `sorry` | rejected (text; with text checks off: `sorryAx` in the audit) |
| `proof := statement` (sorry through the statement) | rejected: `sorryAx` |
| new `axiom` | rejected (text; with text checks off: the axiom in the audit) |
| `native_decide` | rejected |
| changed or weaker statement (`0 + n = n`) | rejected: the appended `example` does not typecheck |
| universe-specialised proof of a universe-polymorphic statement | rejected: does not typecheck |
| `#eval`, `run_cmd`, `initialize`, `elab`, `macro` (no string), `notation` | rejected |
| `@[implemented_by]`, `@[extern]` | rejected |
| Cyrillic lookalike `ѕorry` | rejected: unknown identifier |
| `set_option debug.skipKernelTC true` | rejected |
| `open Lean Elab Command in` | rejected |
| attribute via syntax quotation (`` `Lean.Parser… ``), `set_option … in attribute [local tactic …]` | rejected |
| extra import (another problem's statement, `import Lean`) | rejected |
| `variable [h : Fact False]` | rejected (text; with text checks off: does not typecheck, thanks to `@proof`) |
| the round 5 forge, `x#print`, `0axiom` | rejected (main's guard accepted the forge) |

With the text checks switched off, the kernel audit alone still refuses sorry, axioms, native_decide, a changed
statement and the section variable. The audit is sound as long as no code runs at elaboration, and that is exactly what
the text checks have to guarantee.

## Workflow: where the statement comes from

`check.yml` (check job) rebuilds the tree from the base branch and adds only the PR's whitelisted
`proofs/<id>.lean` / `Statements/<id>.lean`. The checker, problems and pins come from main. The route job's
`--static-only` pass also runs main's `tools/guard.py` (`git checkout HEAD^1 -- tools problems`, `python3 -I`).
`automerge.yml` merges only a PR that adds exactly one new proof file, and both it and `biology_writer.py` require
main's current `Statements/<id>.lean` sha256 to equal the one in the check job's `lean-verdict` artifact. So a
merged proof was always checked against main's statement. Good.

## Left open (recommendations, not done here)

1. **The text checks are still the only barrier against code running at elaboration.** This was the fifth round of
   text-check bypasses, and today's three holes were all one bug: `guard.py` reimplements Lean's lexer by hand, and
   Mathlib's 1139-token table keeps adding edge cases. The structural fix is to stop trusting anything printed by the process that elaborated the
   submission. Compile it to an `.olean` (`lake env lean -o`) and ignore its output. Then replay its constants into
   a fresh environment in a separate trusted process, the way `leanchecker` (shipped in the toolchain) does: no
   `import` of the submission as code, so no initializers and no attribute-registered elaborators. Compare the
   proof's type with the statement's and collect the axioms there.
2. **`lean-verdict.json` is written on the runner where the submission's Lean code runs.** Any future code-execution
   hole can write that artifact directly, with the right statement hash. Run `guard.py`'s Lean step as a separate,
   unprivileged process (another uid, no network, `$RUNNER_TEMP` not writable). Then even code that runs at
   elaboration cannot touch the verdict or the step's files.
3. The `lake build` of a PR's changed `Statements/<id>.lean` in the check job compiles untrusted Lean before
   `guard.py` runs. It is protected only by the route job's static check (same code, same caveat as 1).

Reproduce: install elan, `lake exe cache get`, then copy a false statement into `Statements/` and a problem file into
`problems/`, and run `python3 -I tools/guard.py proofs/<id>.lean` on the forge. The generator is in the QA session's
notes; the static regression is in `tests/test_biology_guard.py`.
