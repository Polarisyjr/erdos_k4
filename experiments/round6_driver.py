"""Round 6 driver: compile round6_c4tool.cpp and print the quadrilateral pattern counts used in
proofs/conlon_round6_three_constraints.md.  Local searches are long; pass --search to run them
(each run is bounded by the time limit given on the command line of round6_c4tool).

Usage: python3 experiments/round6_driver.py [--search]
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = "/tmp/round6_c4tool"


def sh(args):
    r = subprocess.run(args, capture_output=True, text=True, check=True)
    return r.stdout.strip()


def main():
    subprocess.run(["g++", "-O2", "-std=c++17", "-o", BIN, os.path.join(HERE, "round6_c4tool.cpp")], check=True)
    print("== host quadrilateral counts (all lines one color) ==")
    for q in (5, 7):
        for h in ("monsterA", "v5", "wenger"):
            print(sh([BIN, "stats", h, str(q), "all", "0"]))
    print("== Theorem A: alternating-free colorings (A1 Monster A, A2 v5) and pair-free coloring (A3 Wenger) ==")
    for q in (7, 11, 13):
        print(sh([BIN, "stats", "monsterA", str(q), "lin"]))
        print(sh([BIN, "stats", "v5", str(q), "slope"]))
        print(sh([BIN, "stats", "wenger", str(q), "slope", str((q - 1) // 2)]))
    print("== Sidon slope colorings (v5: union of the two slope sets has no quadrilateral; Monster A: shown for contrast) ==")
    for q in (5, 7, 11):
        print(sh([BIN, "stats", "monsterA", str(q), "sidon"]))
        print(sh([BIN, "stats", "v5", str(q), "sidon"]))
    print("== Monster A, cubic coloring attaining the two-layer bound q^4(q-1)/2 (Theorem B1') ==")
    for q in (5, 7, 11):
        print(sh([BIN, "stats", "monsterA", str(q), "cubic"]))
    if "--search" in sys.argv:
        print("== local search, forbid 2+2 / alt / pair ==")
        for q, secs in ((5, 60), (7, 240)):
            for h in ("monsterA", "v5", "wenger"):
                for seed in (1, 2, 3):
                    print(sh([BIN, "search", h, str(q), "22", str(secs), str(seed)]))
        for h in ("monsterA", "v5", "wenger"):
            for f in ("alt", "pair"):
                print(sh([BIN, "search", h, "7", f, "240", "1"]))


if __name__ == "__main__":
    main()
