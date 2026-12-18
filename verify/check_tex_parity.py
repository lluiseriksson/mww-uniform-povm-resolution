import hashlib
import json
import os
import re
import subprocess
import sys

repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
tex_path = os.path.join(repo, "paper", "main.tex")
pdf_path = os.path.join(repo, "paper", "main.pdf")
zf_path = os.path.join(repo, "verify", "zero_float_certs.json")
hp_path = os.path.join(repo, "verify", "hp_check_report.json")

with open(tex_path, "r", encoding="utf-8") as f:
    tex = f.read()
with open(zf_path, "r", encoding="utf-8") as f:
    zf = json.load(f)
with open(zf_path, "rb") as f:
    zf_sha = hashlib.sha256(f.read()).hexdigest()
with open(hp_path, "r", encoding="utf-8") as f:
    hp = json.load(f)

# 1. Single documentclass, canonical author, zero forbidden phrasing
assert tex.count(r"\documentclass") == 1, "Expected exactly 1 \\documentclass"
assert r"\author{Lluis Eriksson}" in tex, "Missing canonical author Lluis Eriksson"
assert "Lluís" not in tex and r"Llu\'is" not in tex and r"Llu\'{\i}s" not in tex, "Found accented author!"
assert "axiom-free" not in tex.lower() and "no axioms" not in tex.lower(), "Found forbidden axiom-free phrasing!"

# 2. Zero dashes (--, ---, U+2013, U+2014) in tex (ignoring comment separator lines % ====)
for i, ln in enumerate(tex.splitlines(), 1):
    if ln.lstrip().startswith("%"):
        continue
    assert "--" not in ln, f"Found '--' in main.tex line {i}: {ln}"
    assert "\u2013" not in ln and "\u2014" not in ln, f"Found Unicode dash in main.tex line {i}: {ln}"

# Check PDF extracted text for Unicode en-dash / em-dash
pdf_txt = subprocess.run(["pdftotext", pdf_path, "-"], capture_output=True, text=True, check=True).stdout
assert "\u2013" not in pdf_txt and "\u2014" not in pdf_txt, "Found Unicode en/em-dash in main.pdf!"
assert "Lluis Eriksson" in pdf_txt and "Lluís" not in pdf_txt, "Author check failed in main.pdf!"

# 3. SHA-256 parity
assert zf_sha in tex, f"SHA-256 mismatch: {zf_sha} not in main.tex"

# 4. Exact rational parity in Table 1 and Table A.1
for d_str in ["2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "20"]:
    frac = zf["lambda_U_exact"][d_str]
    assert f"${frac}$" in tex, f"Missing exact lambda_U({d_str}) = {frac} in main.tex"

for d_str in ["2", "3", "4", "5", "6", "7", "8", "9", "10", "11"]:
    frac = zf["werner_complex_exact"][d_str]
    assert f"${frac}$" in tex, f"Missing exact W_complex({d_str}) = {frac} in main.tex"

for d_str in ["3", "5", "7", "9", "11"]:
    lr2 = zf["werner_real_odd_sq_exact"][d_str]["lam_R_sq"]
    wr2 = zf["werner_real_odd_sq_exact"][d_str]["W_R_sq"]
    assert f"${lr2}$" in tex, f"Missing exact lam_R_sq({d_str}) = {lr2}"
    assert f"${wr2}$" in tex, f"Missing exact W_R_sq({d_str}) = {wr2}"

# 5. Decimal parity against 50-digit hp_check_report.json (rounded to table decimal places)
from decimal import Decimal, ROUND_HALF_UP
def fmt(s: str, places: int) -> str:
    q = Decimal("1").scaleb(-places)
    return str(Decimal(s).quantize(q, rounding=ROUND_HALF_UP))

# Table 1 check (d in {2..10, 20, 21, 50, 51, 100, 101})
t1_ds = {2, 3, 4, 5, 6, 7, 8, 9, 10, 20, 21, 50, 51, 100, 101}
for row in hp["table1"]:
    if row["d"] in t1_ds:
        for key, pl in [("lam_30", 10), ("sqrt_d_lam_30", 10), ("thresh_30", 10), ("c2_eff_30", 8)]:
            s = fmt(row[key], pl)
            assert s in tex, f"Table 1 mismatch d={row['d']} {key}: expected {s}"

# Table 2 check
for row in hp["table2_dyson"]:
    for key, pl in [("lam_R_30", 10), ("lam_C_30", 10), ("lam_H_30", 10), ("ratio_RC_30", 7), ("ratio_HC_30", 8)]:
        s = fmt(row[key], pl)
        assert s in tex, f"Table 2 mismatch d={row['d']} {key}: expected {s}"

# Table 3 check
for row in hp["table3_asym"]:
    for key, pl in [("L_mean_30", 10), ("theta_star_30", 10), ("E_star_30", 10), ("E_half_30", 10)]:
        s = fmt(row[key], pl)
        assert s in tex, f"Table 3 mismatch q={row['q']} {key}: expected {s}"

# Table 4 check
for row in hp["table4_werner"]:
    for key, pl in [("W_C_30", 10), ("lam_C2_30", 10), ("ratio_C_30", 7), ("W_R_30", 10), ("lam_R2_30", 10), ("ratio_R_30", 7)]:
        s = fmt(row[key], pl)
        assert s in tex, f"Table 4 mismatch d={row['d']} {key}: expected {s}"

print("TEX_PARITY_AND_DASH_AUDIT_ALL_PASS")
