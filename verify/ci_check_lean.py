import pathlib, re

basic = pathlib.Path("UniformPovm/Basic.lean").read_text(encoding="utf-8")
# Strip block comments /- ... -/ and line comments -- ...
code = re.sub(r"/-.*?-/", "", basic, flags=re.S)
code = re.sub(r"--.*", "", code)
for bad in ["sorry", "admit", "native_decide", "axiom "]:
    assert bad not in code, f"Forbidden token {bad} found in Basic.lean code"

out = pathlib.Path("audit_out.txt").read_text(encoding="utf-8")
for bad in ["sorryAx", "Classical.choice", "Lean.ofReduceBool", "Lean.trustCompiler"]:
    assert bad not in out, f"Disallowed axiom {bad} in Audit.lean output"
cnt = out.count("UniformPovm.")
assert cnt == 16, f"Expected 16 audited theorems, got {cnt}"
print("LEAN_AXIOM_AUDIT_CLEAN_16_THEOREMS")
