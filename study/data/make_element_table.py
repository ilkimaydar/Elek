"""Writes elements_40.csv and pair_enthalpies_40.csv: the values of matminer 0.10.1 behind every count of our experiments, with every digit of the files. usage: MAT_TABLES=folder python3 make_element_table.py"""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "code")); from eltab import SYM, POOL40
D = os.environ["MAT_TABLES"].rstrip("/") + "/"; col = lambda f: [l.split()[0] if l.split() else "" for l in open(D + f + ".table")]
COLS = [("atomic_radius_pm", "MiracleRadius"), ("melting_temperature_K", "MeltingT"), ("molar_mass_g_per_mol", "AtomicWeight"), ("molar_volume_cm3_per_mol", "MolarVolume"), ("electronegativity", "Electronegativity"), ("supply_index", "HHIp"), ("group", "Column")]
V = {k: col(f) for k, f in COLS}
def electrons(s): g = int(V["group"][SYM.index(s)]); return 3 if s == "La" else g - 10 if g > 12 else g
with open(os.path.join(HERE, "elements_40.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["element", "electron_count"] + [k for k, _ in COLS]); [w.writerow([s, electrons(s)] + [V[k][SYM.index(s)] for k, _ in COLS]) for s in POOL40]
H = {}
for l in open(D + "MiedemaLiquidDeltaHf.tsv"):
    t = l.split()
    if len(t) == 3 and t[0] in POOL40 and t[1] in POOL40: H[t[0], t[1]] = H[t[1], t[0]] = t[2]
with open(os.path.join(HERE, "pair_enthalpies_40.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["kJ/mol at equal parts"] + POOL40); [w.writerow([a] + ["" if a == b else H[a, b] for b in POOL40]) for a in POOL40]
print(len(POOL40), "elements,", len(H) // 2, "pairs")
