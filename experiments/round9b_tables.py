# Round 9b: turn the verified best runs (output of round9b_verify.py) into the markdown tables of
# section 6 of the round 9b note, and fit the exponent of the random-alpha 2+2 optimum.
# Usage: python3 round9b_tables.py verify_output.txt
import re
import sys

import numpy as np

rows = {}
for line in open(sys.argv[1]):
    m = re.match(r"\s+(\w+)\s+(\d+)\s+(22|pair)\s+(\d+)\s+([\d.]+)\s+[\d.]+\s+\d+\s+\d+\s+\d+\s+(\d+)\s+(\d+)\s+(\d+)\s+\d+\s+(\S+)\s+(\S+)\s+(seed|rnd)", line)
    if not m:
        continue
    tag, q, mode, I = m.group(1), int(m.group(2)), m.group(3), int(m.group(4))
    n22, nrrbb = int(m.group(6)), int(m.group(7))
    bnd = m.group(10)
    init = "S" if m.group(11) == "seed" else "r"
    ok = (n22 == 0) if mode == "22" else (nrrbb == 0)
    assert ok, line
    rows[(tag, q, mode)] = (I, init, bnd)

names = {"a2": "v5 $a^2$", "a2p1": "$a^2$ 改 10%", "k2": "$k_2$（K2）", "norm": "$N(a)$（$q=9$）",
         "fa1": "随机 $f(a)$", "a3": "$a^3$", "twoval1": "随机两值", "rand1": "随机 1", "rand2": "随机 2",
         "b2": "$b^2$", "e": "$e$", "const": "常数"}
order = ["a2", "k2", "norm", "a2p1", "fa1", "a3", "twoval1", "rand1", "rand2", "b2", "e", "const"]
qs = [5, 7, 9, 11, 13]
for mode in ["22", "pair"]:
    hdr = "| $\\alpha$ | " + " | ".join(f"$q={q}$" for q in qs) + (" | 定理 A 界 $/q^5$（$q=11$） |" if mode == "22" else " |")
    print(hdr)
    print("|" + "---|" * (len(qs) + 1 + (1 if mode == "22" else 0)))
    for tag in order:
        cells = []
        have = False
        for q in qs:
            if (tag, q, mode) in rows:
                I, init, bnd = rows[(tag, q, mode)]
                cells.append(f"{I / q ** 5:.3f}{init}")
                have = True
            else:
                cells.append("—")
        if not have:
            continue
        extra = ""
        if mode == "22":
            b = rows.get((tag, 11, "22"))
            extra = f" | {float(b[2]) * 11:.2f}" if b and b[2] != "-" else " | —"
        print(f"| {names[tag]} | " + " | ".join(cells) + extra + " |")
    print()
# exponent fit for random alpha, q = 5..11 (q = 13 searches are under-powered)
for tag in ["rand1", "rand2"]:
    qq = [q for q in [5, 7, 9, 11] if (tag, q, "22") in rows]
    I = [rows[(tag, q, "22")][0] for q in qq]
    c = np.polyfit(np.log(qq), np.log(I), 1)
    print(f"fit {tag}: I ~ q^{c[0]:.2f} over q={qq}")
