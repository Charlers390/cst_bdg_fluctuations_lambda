import pathlib
import re

p = pathlib.Path("docs/step3_lambda_nogo_theorem.md")
t = p.read_text(encoding="utf-8")
cn = re.findall(r"[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef]", t)
print("cn_chars =", len(cn), cn[:20])
tags = {k: t.count(k) for k in ["[exact]", "[conditional]", "[diagnostic]", "[open]", "[bound]"]}
print("tags:", tags)
print("Theorem 3.1 lines:")
for l in t.splitlines():
    if "Theorem 3.1" in l:
        print("  ", l.strip()[:220])
print("has display LaTeX:", "$$" in t, "| inline $ count:", t.count("$"))
for kw in ["N_bar_max", "4,000", "4000", "asymptotic", "finite-volume", "extrapolat", "conditional"]:
    lines = [l.strip()[:200] for l in t.splitlines() if kw in l]
    print(f"--- {kw} ({len(lines)}):")
    for l in lines[:8]:
        print("   ", l)