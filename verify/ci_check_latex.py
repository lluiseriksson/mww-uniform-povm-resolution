import pathlib, re
log = pathlib.Path("build.log").read_text(encoding="utf-8", errors="replace")
hits = [ln for ln in log.splitlines() if re.search(r"Warning|Overfull|Underfull|Error", ln)]
assert not hits, "LaTeX warnings found:\n" + "\n".join(hits)
print("LATEX_ZERO_WARNINGS_OK")
