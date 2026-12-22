"""Writes cases for the realistic-passive comparison: same potholes, angles -3..36 deg, several bushing stiffnesses."""
import math
angles = [-3, 0, 3, 18, 28, 36]
with open('cases_bush_car.txt', 'w') as f:
    for d in [0.025, 0.05, 0.075, 0.10]:
        for L in [0.3, 0.6, 1.0]:
            for mph in [15, 25, 35, 45]:
                v = mph * 0.44704
                for kb in [0, 1.5e5, 3e5, 6e5, 1e6]:          # N/m (0 = rigid)
                    cb = 0.5 * math.sqrt(kb * 40) if kb else 0  # damping ratio ~0.25 with 40 kg wheel
                    for a in angles:
                        f.write(f"pothole {d} {L} {v:.3f} {a} {kb:.0f} {cb:.1f}\n")
with open('cases_bush_rig.txt', 'w') as f:
    def w(road, d, L, v):
        for kb in [0] + [1100 * r for r in (6, 12, 24, 40)]:  # scaled by the same ratio to the rig spring
            cb = 0.5 * math.sqrt(kb * 0.85) if kb else 0
            for a in angles:
                f.write(f"{road} {d} {L} {v} {a} {kb:.0f} {cb:.2f}\n")
    for d in [0.004, 0.008, 0.012, 0.016, 0.020]:
        for L in [0.04, 0.08, 0.12]:
            for v in [1.5, 2.4, 3.5]:
                w('pothole', d, L, v)
    for d in [0.008, 0.012, 0.016]:
        for v in [1.9, 2.4, 2.7]:
            w('step', d, 0, v)
