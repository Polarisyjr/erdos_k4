"""round11c: constants in Theorem 1.
star(q)  = q^4 (1 + sqrt(4q-3)) / (2(q-1))     (fibre-wise Reiman bound for |L_star|)
paper    : star(q) + 4 q^3 <= q^{7/2} + 6 q^3   (claimed)
sharpened: star(q) + q^3   <= q^{7/2} + 3 q^3   (discards <= 1 per plane)
Analytic proof of star(q) <= q^{7/2} + 2 q^3 for q >= 2 is in the report; here we scan all integers.
"""
import math
worst_paper = worst_sharp = worst_star = -1e18
arg = {}
for q in range(2, 2_000_001):
    star = q ** 4 * (1 + math.sqrt(4 * q - 3)) / (2 * (q - 1))
    r_star = (star - q ** 3.5) / q ** 3          # must be <= 2
    r_paper = (star + 4 * q ** 3 - q ** 3.5 - 6 * q ** 3) / q ** 3  # must be <= 0
    r_sharp = (star + q ** 3 - q ** 3.5 - 3 * q ** 3) / q ** 3      # must be <= 0
    if r_star > worst_star: worst_star, arg['star'] = r_star, q
    if r_paper > worst_paper: worst_paper, arg['paper'] = r_paper, q
    if r_sharp > worst_sharp: worst_sharp, arg['sharp'] = r_sharp, q
    if q <= 9:
        print(f"[const] q={q}: star={star:.2f}, star+4q^3={star+4*q**3:.1f} <= q^3.5+6q^3={q**3.5+6*q**3:.1f}; "
              f"star+q^3={star+q**3:.1f} <= q^3.5+3q^3={q**3.5+3*q**3:.1f}; q^4={q**4}")
print(f"[const] q in [2,2e6]: max (star - q^3.5)/q^3 = {worst_star:.4f} at q={arg['star']} (need <= 2); "
      f"max paper slack violation = {worst_paper:.4f} at q={arg['paper']} (need <= 0); "
      f"max sharpened violation = {worst_sharp:.4f} at q={arg['sharp']} (need <= 0); "
      f"limit (star - q^3.5)/q^3 -> 1/2")
assert worst_star <= 2 and worst_paper <= 0 and worst_sharp <= 0
print("[const] OK")
