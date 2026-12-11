#!/usr/bin/env python3
"""Check one biology submission with Lean and print a JSON verdict.

    python3 -I tools/guard.py proofs/<id>.lean       a proof: must prove Statements/<id>.lean exactly
    python3 -I tools/guard.py Statements/<id>.lean   a statement: must compile and declare the expected theorem
    options: --root DIR (repository root, default: this script's parent), --lake PATH, --timeout SECONDS,
             --static-only (the text checks only, no Lean)

A proof is accepted only when all of these hold:
  1. the path is proofs/<id>.lean, problems/<id>.json exists and Statements/<id>.lean exists;
  2. the text, comments and strings removed, has no `sorry`, `admit`, `axiom`, `native_decide`, no
     metaprogramming or syntax extension (macro, elab, syntax, notation, run_cmd, #eval, #exit, ...), no meta-level
     API (IO, MetaM, Lean.Elab, MessageData, sorryAx, ...), no attribute beyond tags such as simp (an attribute such as
     @[command_elab] or @[tactic] would run the file's own code), no string literal (in a proof; no interpolation in a
     statement), no `set_option` outside a short allowlist, and imports only Mathlib and the problem's statement module;
  3. it compiles with `lake env lean`, followed by lines this script appends: an `example` that re-states the
     statement's exact type (`type_of% @_root_.Bio.<ident>.statement`) and must be closed by
     `@_root_.Bio.<ident>.proof`, then a secret marker and `#print axioms _root_.Bio.<ident>.proof`;
  4. after the marker there is exactly one axiom report, from the appended command, listing only
     propext, Classical.choice and Quot.sound.
Exit status: 0 accepted, 1 rejected, 2 checker fault.
"""
import json
import os
import re
import secrets
import subprocess
import sys

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
ID_RE = re.compile(r"^[a-z0-9][a-z0-9-]{2,99}$")
# Keywords refused anywhere in the code (not as part of a dotted name such as `List.prefix`). Every entry that can run
# code at elaboration time is here: such code could print a forged `#print axioms` report (the kernel audit below) and
# exit before the real one. `by_elab` is listed in its own right: the leading `by_` means the `elab` entry's lookbehind
# (no word char before) never matches it. The maths lane's tools/lint.py bans `by_elab` the same way.
FORBIDDEN = [
    "sorry", "admit", "axiom", "native_decide", "unsafe", "implemented_by", "extern", "opaque",
    "macro", "macro_rules", "syntax", "elab", "elab_rules", "declare_syntax_cat", "notation",
    "infix", "infixl", "infixr", "prefix", "postfix", "initialize", "builtin_initialize",
    "run_cmd", "run_tac", "run_elab", "run_meta", "by_elab",
    "notation3",  # (round 5) Mathlib's notation command (the lookahead keeps `notation` from matching it)
    "unif_hint",  # (round 2) a unification hint changes what the elaborator accepts as the statement's type
]
# Patterns refused anywhere in the code, ported from the maths lane's tools/lint.py (site main): the meta-level API that
# only an elaborator could run (and that no proof needs), the axiom `sorryAx` named directly, the kernel/compiler
# escape hatches, and option tricks. Most of it is inert without a way to register code, but every entry here is one
# less thing the attribute allowlist below must be right about.
BANNED_RE = [
    r"\bsorryAx\b", r"\bmeta\b", r"\bpartial\b", r"\bunsafe\w*", r"\b(Base|E)?IO\b", r"\bd?simproc\w*", r"\bregister_\w+",
    r"\bdeclare_\w+", r"\baddDecl\w*", r"\bwithOptions\b", r"\bskipKernel\w*", r"\bdebug\.", r"MessageData",
    r"\b(MonadLog|logMessage|logInfo|logAt|logError|logWarning)\b", r"\b(CommandElabM|CoreM|TermElabM|MetaM|TacticM)\b",
    r"\b(CommandElab|TermElab|Tactic|Macro|Delab|Unexpander)\s*:=", r"\bdbg\w*",
    r"\b(reduceBool|reduceNat|ofReduceBool|ofReduceNat|trustCompiler)\b", r"\bElab\.", r"\bLean\.(Elab|Meta|Compiler|Environment|IR|Parser)\b",
]
# The meta-level namespaces themselves, outside the import lines. The names above can be reached without their prefix
# (`open Lean Elab Command in`, then `getMainGoal`, `modifyEnv`, ``printAxioms`), and some tactics run a definition of
# the file as tactic code (`aesop (add safe tactic foo)`): such a definition could register an elaborator through the
# environment and forge the audit. A proof or a statement needs none of these namespaces, nor a name literal or a syntax
# quotation (the backtick).
BANNED_NS_RE = [r"\bLean\b", r"\bMathlib\b", r"\bBatteries\b", r"\bAesop\b", r"\bQq\b", r"\bProofWidgets\b", r"\bStd\.Tactic\b", "`"]
# Attributes: an attribute can register a definition of the file as code Lean then runs while it elaborates the rest of
# the file (@[command_elab], @[term_elab], @[tactic], @[macro], @[delab], @[app_unexpander], @[simproc], @[norm_num],
# @[positivity], @[aesop ... tactic], @[env_linter], ...). Such code can read this very file (the secret marker included)
# and log a forged `#print axioms` report at the audit's position, or replace the #print axioms elaborator outright.
# So only attributes that merely tag a theorem or a definition are accepted, in @[...] and in `attribute [...]`.
# Word boundaries the way Lean's lexer sees them, not Python's `\w` (QA round 5, 10 Dec). Lean reads the longest token:
# a symbol token from Mathlib's notation table may END in a character that Python counts as a word character (`ᵀ`,
# `+ᵥ`, `∑'`, `ℝ≥0`, `→ₗ`), and a number or an identifier ends where a token starts (`x#eval`, `0axiom`). So `(M)ᵀ#eval`,
# `() +ᵥIO.println` or `def a := x#print` hid #eval, IO, axiom, ... from every `(?<![\w.])`-style check, and a proof
# forged the audit (a hidden #eval wrote a fake marker and a clean axiom report to stdout, then exited 0).
# The rule now: a banned word is part of a longer name only when a plain ASCII identifier (dotted components each
# starting with a letter or _) runs up to it from whitespace or the start of the file; anything else counts as the word.
# After the word, Lean's own identifier characters (isIdRest in Init/Meta/Defs.lean) decide whether the name goes on.
LEAN_ID_REST = ("A-Za-z0-9_'!?α-ωΑ-Ωϊ-ϻἀ-῾℀-⅏\U0001d49c-\U0001d59f"
                "À-ÖØ-öø-ÿĀ-ſ₀-₉ₐ-ₜᵢ-ᵪⱼ")
WORD_END = r"(?![%s])" % LEAN_ID_REST
_ASCII_NAME_TAIL = re.compile(r"(?:^|(?<=\s))[A-Za-z_][A-Za-z0-9_'!?]*(?:\.[A-Za-z_][A-Za-z0-9_'!?]*)*\.?$")


def inside_plain_name(code, pos):
    """True when code[pos:] continues a plain ASCII identifier that starts after whitespace (or at the file start)."""
    j = pos
    while j > 0 and (code[j - 1].isascii() and (code[j - 1].isalnum() or code[j - 1] in "_'!?.")):
        j -= 1
    return j < pos and bool(_ASCII_NAME_TAIL.search(code[max(0, j - 1):pos] if j > 0 else code[:pos]))


def find_words(pattern, code):
    """The matches of `pattern` (a regex that starts at the word) not inside a longer plain name."""
    return [m for m in re.finditer(pattern, code) if not inside_plain_name(code, m.start())]


def _lean_bounds(pat):
    """A pattern written with Python's \\b at its ends, as (regex without the leading \\b, needs a word start)."""
    start = pat.startswith(r"\b")
    core = pat[2:] if start else pat
    if core.endswith(r"\b"):
        core = core[:-2] + WORD_END
    assert r"\b" not in core, pat
    return core, start


ATTR_OK = re.compile(r"^(local\s+|scoped\s+)?-?(simp|reducible|irreducible|instance|norm_cast|push_cast|ext|symm|refl|trans|"
                     r"gcongr|fun_prop|nolint\s+[A-Za-z_ ]+)(\s+(high|low|mid|default|\d{1,4}))?$")
SET_OPTION_OK = re.compile(r"^(maxHeartbeats|maxRecDepth|synthInstance\.maxHeartbeats|synthInstance\.maxSize|"
                           r"linter\.[A-Za-z0-9_.]+|pp\.[A-Za-z0-9_.]+|warningAsError|tactic\.hygienic)$")


def ident_of(pid):
    return pid.replace("-", "_")


def strip_comments_and_strings(src, strings=None):
    """The code of a Lean file with comments, strings and char literals blanked (newlines kept). The contents of every
    string literal (plain or raw) are appended to `strings` when a list is given.

    It must read the file the way Lean's lexer does, or code can hide from the checks: «...» identifiers are read before
    comment markers (`def «/-»` is a definition, not a comment: the maths lane's 1 Dec desync), and raw strings
    r"..." / r#"..."# end only at a quote followed by as many # (a plain-string reading ended `r#"""#` early)."""
    out, i, n = [], 0, len(src)
    while i < n:
        # (round 5) `r"` / `r#"` in code right after a word character: Lean may read a raw string there (after a number
        # or a token such as `+ᵥ`: `0r"\"` is the raw string `\`), while this reader saw a name then a plain string in
        # which `\"` does not end it, so code up to the next quote was blanked here and run by Lean. Ambiguous: refused.
        if src[i] == "r" and i > 0 and (src[i - 1].isalnum() or src[i - 1] in "_'.!?") and re.match(r'r#*"', src[i:i + 300]):
            return None
        if src[i] == "\u00ab":
            j = src.find("\u00bb", i + 1)
            if j < 0:
                return None  # unterminated «identifier»
            out.append(src[i:j + 1]); i = j + 1  # kept: an identifier is code, scanned like the rest
        elif src[i] == "r" and (i == 0 or not (src[i - 1].isalnum() or src[i - 1] in "_'.!?\u00bb")) \
                and re.match(r'r#*"', src[i:i + 300]):
            hashes = re.match(r'r(#*)"', src[i:i + 300]).group(1)
            start = i + 2 + len(hashes)
            j = src.find('"' + hashes, start)
            if j < 0:
                return None  # unterminated raw string
            if strings is not None:
                strings.append(src[start:j])
            out.append(' "" ' + "\n" * src.count("\n", start, j)); i = j + 1 + len(hashes)
        elif src.startswith("--", i):
            j = src.find("\n", i)
            j = n if j < 0 else j
            i = j
        elif src.startswith("/-", i):
            depth, i = 1, i + 2
            while i < n and depth:
                if src.startswith("-/", i):
                    depth, i = depth - 1, i + 2
                elif src.startswith("/-", i):
                    depth, i = depth + 1, i + 2
                else:
                    if src[i] == "\n":
                        out.append("\n")
                    i += 1
            if depth:
                return None  # unterminated comment
            out.append(" ")
        elif src[i] == '"':
            i += 1
            start = i
            while i < n and src[i] != '"':
                i += 2 if src[i] == "\\" else 1
            if i >= n:
                return None  # unterminated string
            if strings is not None:
                strings.append(src[start:i])
            out.append(' "" ' + "\n" * src.count("\n", start, i))
            i += 1
        elif src[i] == "'" and i + 2 < n and (src[i + 2] == "'" or (src[i + 1] == "\\" and i + 3 < n and src[i + 3] == "'")):
            # a char literal such as 'a' or '\n' (not a primed identifier like h')
            # (round 5) Mathlib tokens end in a prime (`∑'`, `⁻¹'`, `''`, `×'`, `Σ'`): `∑'"'` is that token and then a
            # string for Lean, a char literal here. A quote char literal is accepted only after a space or an opening.
            if (src[i + 1] == '"' or src[i + 1:i + 3] == '\\"') and i > 0 and not (src[i - 1].isspace() or src[i - 1] in "([{,\u27e8"):
                return None
            if i > 0 and (src[i - 1].isalnum() or src[i - 1] in "_'.!?"):
                # (round 5) a token ending in a letter-like character (`ᵀ`, `+ᵥ`) is not an identifier: Lean reads the
                # `'"'` after it as a char literal, while this reader took the `'` as a prime and the `"` as the start of a
                # string, so code up to the next quote was blanked here and run by Lean. Ambiguous: refused.
                if src[i + 1] == '"' or src[i + 1:i + 3] == '\\"':
                    return None
                out.append(src[i]); i += 1
            else:
                i += 4 if src[i + 1] == "\\" else 3
                out.append(" ")
        else:
            out.append(src[i]); i += 1
    return "".join(out)


def static_problems(code, kind, pid, strings=()):
    """Text checks on the comment-free code. kind: 'proof' or 'statement'. strings: the file's string literals."""
    errs = []
    # String literals: a proof needs none, and an interpolated one (s!"{...}", m!"...", throwError "...") holds terms the
    # checks below never see (blanked with the string), e.g. a by_elab. A statement may hold plain text, never a brace.
    if kind == "proof" and strings:
        errs.append("string literals are not allowed in a proof")
    elif any("{" in t for t in strings):
        errs.append("braces inside a string literal (interpolation) are not allowed")
    # Section variables (proofs): the audit's `example : type_of% @_root_.Bio.<ident>.statement := _root_.Bio.<ident>.proof`
    # is appended to this file, so it elaborates inside whatever scope the file leaves open. A `variable [h : Fact False]`
    # left at the end (no `end` needed) is an instance-implicit variable with no dependencies: Lean includes it in every
    # later declaration, the example included, so a proof of `[Fact False] → statement` passed as a proof of `statement`
    # with no axiom at all. A proof states its own binders instead.
    if kind == "proof":
        for w in ("variable", "variables", "include", "omit"):
            if find_words(w + WORD_END, code):
                errs.append("forbidden in a proof: %s (put the binders in the theorem itself: the audit runs in this file's scope)" % w)
    for pat in BANNED_RE:
        core, start = _lean_bounds(pat)
        ms = find_words(core, code) if start else list(re.finditer(core, code))
        if ms:
            errs.append("forbidden: %s" % ms[0].group(0).strip())
    body = re.sub(r"(?m)^\s*import\s+\S+[^\n]*$", "", code)
    for pat in BANNED_NS_RE:
        core, start = _lean_bounds(pat)
        ms = find_words(core, body) if start else list(re.finditer(core, body))
        if ms:
            errs.append("forbidden outside the imports: %s (meta-level namespace, name literal or quotation)" % ms[0].group(0))
    for m in re.finditer(r"@\[([^\]]*)\]", code):
        for a in m.group(1).split(","):
            if not ATTR_OK.match(a.strip()):
                errs.append("attribute @[%s] is not allowed (only tags such as simp, reducible, instance, ext)" % a.strip()[:60])
    for m in find_words(r"attribute" + WORD_END + r"(\s*\[([^\]]*)\])?", code):
        if m.group(1) is None:
            errs.append("attribute without [...] is not allowed")
            continue
        for a in m.group(2).split(","):
            if not ATTR_OK.match(a.strip()):
                errs.append("attribute [%s] is not allowed (only tags such as simp, reducible, instance, ext)" % a.strip()[:60])
    for w in FORBIDDEN:
        if kind == "statement" and w == "sorry":
            continue
        if find_words(re.escape(w) + WORD_END, code):
            errs.append("forbidden: %s" % w)
    # Every `#` command (#eval, #exit, #print, ...): a proof needs none, and #exit would skip the audit. Whatever comes
    # before it: `x#eval` is the identifier x, then #eval.
    for h in sorted(set(re.findall(r"#[A-Za-z_][%s]*" % LEAN_ID_REST, code))):
        errs.append("forbidden command: %s" % h)
    if "eval%" in code:
        errs.append("forbidden: eval%")
    for m in find_words(r"set_option" + WORD_END + r"\s*([^\s]*)", code):
        if not SET_OPTION_OK.match(m.group(1)):
            errs.append("set_option %s is not allowed" % m.group(1))
    # Imports only as plain `import <module>` lines (the check below reads one module per line): no `public import`,
    # `meta import` or `import runtime` of the module system, which the line check would not see.
    for m in find_words(r"import" + WORD_END, code):
        a, b = code.rfind("\n", 0, m.start()) + 1, code.find("\n", m.end())
        if not re.fullmatch(r"[ \t]*import[ \t]+[^\s]+[ \t]*", code[a:b if b >= 0 else len(code)]):
            errs.append("an import must be a line of its own: import <module>")
            break
    if re.search(r"(?m)^\s*module\b", code):
        errs.append("the module system (module, public/meta import) is not allowed")
    # A proof must import its own statement module. Without it, the file could declare a `Bio.<ident>.statement` of its
    # own (`theorem statement : True := trivial`), and the appended audit, which names `_root_.Bio.<ident>.statement`,
    # would then check the proof against that one: any problem "proved" with no axiom (round 3, 9 Dec). With the import,
    # a second declaration of that name is a Lean error ("already declared"). Only the module Statements/<id>.lean
    # builds is accepted: `Statements.«<id>»`, or `Statements.<id>` when the id is a plain identifier (no hyphen);
    # `Statements.<ident>` (hyphens as underscores) would name another file.
    allowed_stmt = {"Statements.«%s»" % pid} | ({"Statements." + pid} if "-" not in pid else set()) if kind == "proof" else set()
    if kind == "proof":
        mods = re.findall(r"(?m)^[ \t]*import[ \t]+(\S+)", code)
        if not any(mod in allowed_stmt for mod in mods):
            errs.append("a proof must import its statement: import Statements.«%s»" % pid)
    for m in re.finditer(r"^\s*import\s+(\S+)", code, re.M):
        mod = m.group(1)
        if mod == "Mathlib" or mod.startswith("Mathlib.") or mod.startswith("Biology.") or mod == "Biology" or mod in allowed_stmt:
            continue
        errs.append("import %s is not allowed (only Mathlib, Biology and the problem's own statement)" % mod)
    if kind == "statement" and len(re.findall(r"\bsorry\b", code)) != 1:
        errs.append("a statement file has exactly one sorry: the body of its theorem")
    return errs


def verdict(v, reason, log="", code=0):
    print(json.dumps({"verdict": v, "reason": reason, "log": log[-6000:]}, ensure_ascii=False))
    return code


def lean_messages(stdout):
    msgs = []
    for line in stdout.splitlines():
        try:
            m = json.loads(line)
        except ValueError:
            continue
        if isinstance(m, dict) and isinstance(m.get("data"), str):
            msgs.append(m)
    return msgs


def render(msgs, stderr):
    lines = []
    for m in msgs:
        p = m.get("pos") or {}
        lines.append("%s:%s:%s: %s: %s" % (os.path.basename(str(m.get("fileName"))), p.get("line"), p.get("column"),
                                          m.get("severity"), m["data"].rstrip()))
    if stderr:
        lines.append(stderr)
    return "\n".join(lines)


def main(argv):
    args, opts, i = [], {"root": None, "lake": "lake", "timeout": "1800"}, 0
    static_only = False
    while i < len(argv):
        a = argv[i]
        if a == "--static-only":
            static_only = True; i += 1
        elif a in ("--root", "--lake", "--timeout") and i + 1 < len(argv):
            opts[a[2:]] = argv[i + 1]; i += 2
        else:
            args.append(a); i += 1
    if len(args) != 1:
        print(__doc__, file=sys.stderr)
        return 2
    root = os.path.abspath(opts["root"] or os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    path = args[0]
    m = re.fullmatch(r"(proofs|Statements)/([^/]+)\.lean", path)
    if not m or not ID_RE.match(m.group(2)):
        return verdict("rejected", "the file must be proofs/<id>.lean or Statements/<id>.lean (lower-case letters, digits, -)", code=1)
    kind = "proof" if m.group(1) == "proofs" else "statement"
    pid = m.group(2)
    ident = ident_of(pid)
    if not os.path.isfile(os.path.join(root, "problems", pid + ".json")):
        return verdict("rejected", "no problem problems/%s.json" % pid, code=1)
    stmt_path = os.path.join(root, "Statements", pid + ".lean")
    if kind == "proof" and not os.path.isfile(stmt_path):
        return verdict("rejected", "problem %s has no reviewed Lean statement yet (Statements/%s.lean): nothing to prove against" % (pid, pid), code=1)
    full = os.path.join(root, path)
    if os.path.islink(full) or not os.path.isfile(full):
        return verdict("rejected", "%s is not a regular file" % path, code=1)
    try:
        src = open(full, encoding="utf-8").read()
    except (OSError, UnicodeDecodeError) as e:
        return verdict("rejected", "cannot read %s as UTF-8: %s" % (path, e), code=1)
    if len(src) > 500_000:
        return verdict("rejected", "file over 500 kB", code=1)
    strings = []
    code = strip_comments_and_strings(src, strings)
    if code is None:
        return verdict("rejected", "unterminated comment, string or \u00abidentifier\u00bb", code=1)
    errs = static_problems(code, kind, pid, strings)
    want_decl = "Bio.%s.%s" % (ident, "proof" if kind == "proof" else "statement")
    if errs:
        return verdict("rejected", "; ".join(errs), code=1)
    if static_only:
        return verdict("accepted", "static checks passed (Lean not run)")

    nonce = "BIO_AUDIT_" + secrets.token_hex(16)
    if kind == "proof":
        # `@` on the proof too: without it, instance-implicit binders of the proof would be filled from instances this
        # file declares, and those instances' axioms are not in the audited `#print axioms _root_.Bio.<ident>.proof`.
        tail = ("\nexample : type_of% @_root_.Bio.{i}.statement := @_root_.Bio.{i}.proof\n"
                "#print \"{n}\"\n#print axioms _root_.Bio.{i}.proof\n").format(i=ident, n=nonce)
    else:
        tail = "\n#check @_root_.Bio.{i}.statement\n#print \"{n}\"\n#print axioms _root_.Bio.{i}.statement\n".format(i=ident, n=nonce)
    sub = os.path.join(root, "BioSubmission_%d.lean" % os.getpid())
    body = src + "\n" + tail
    audit_line = body.count("\n")  # the last line holds the audit command (body ends with a newline)
    with open(sub, "w", encoding="utf-8") as f:
        f.write(body)
    cmd = [opts["lake"], "env", "lean", "--json", "-DautoImplicit=false", "-DrelaxedAutoImplicit=false", sub]
    try:
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, timeout=int(opts["timeout"]))
        rc, out, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired:
        os.unlink(sub)
        return verdict("rejected", "timeout: over %s seconds" % opts["timeout"], code=1)
    except OSError as e:
        os.unlink(sub)
        return verdict("fault", "could not run lake: %s" % e, code=2)
    os.unlink(sub)
    msgs = lean_messages(out)
    log = render(msgs, err)
    if "out of memory" in err:
        return verdict("fault", "Lean ran out of memory", log, 2)
    errors = [x for x in msgs if x.get("severity") == "error"]
    if rc != 0 or errors:
        return verdict("rejected", "does not compile (Lean exit %d)" % rc, log, 1)

    def at(x, line):
        pos = x.get("pos") or {}
        return (os.path.abspath(str(x.get("fileName"))) == sub and x.get("severity") == "information"
                and pos.get("line") == line and pos.get("column") == 0)
    marks = [k for k, x in enumerate(msgs) if x["data"].strip() == nonce and at(x, audit_line - 1)]
    if len(marks) != 1:
        return verdict("rejected", "no axiom report (the appended audit did not run)", log, 1)
    reports = [x for x in msgs[marks[0] + 1:] if re.search(r"depends? on (any )?axioms", x["data"])]
    if len(reports) != 1 or not at(reports[0], audit_line):
        return verdict("rejected", "no unique axiom report after the marker", log, 1)
    rep = reports[0]["data"].strip()
    q = re.escape("'%s'" % want_decl)
    if re.fullmatch(q + r" does not depend on any axioms", rep):
        axioms = set()
    else:
        r = re.fullmatch(q + r" depends on axioms: \[([^\]]*)\]", rep, re.S)
        if not r:
            return verdict("rejected", "unexpected axiom report: %s" % rep[:300], log, 1)
        axioms = {a.strip() for a in r.group(1).replace("\n", " ").split(",") if a.strip()}
    if kind == "statement":
        bad = axioms - ALLOWED_AXIOMS - {"sorryAx"}
        if bad:
            return verdict("rejected", "statement uses forbidden axioms: %s" % ", ".join(sorted(bad)), log, 1)
        return verdict("accepted", "the statement compiles and declares %s; it still needs a human review of the translation" % want_decl, log)
    bad = axioms - ALLOWED_AXIOMS
    if bad:
        return verdict("rejected", "uses forbidden axioms: %s" % ", ".join(sorted(bad)), log, 1)
    return verdict("accepted", "kernel accepted; proves Statements/%s.lean exactly; axioms within propext, Classical.choice, Quot.sound" % pid, log)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
