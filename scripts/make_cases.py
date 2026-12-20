"""Writes the list of test cases (road, depth, length, speed, fork angle) for each scale.

Real car: 4 pothole depths x 3 lengths x 4 speeds (15-45 mph), fork angle 0-45 deg.
Test rig: 5 pothole depths x 3 lengths x 3 speeds, plus 3 step heights x 3 speeds, fork angle 0-45 deg.
"""
angles = range(0, 46)

with open('cases_real_car.txt', 'w') as f:
    for depth in [0.025, 0.05, 0.075, 0.10]:          # m
        for length in [0.3, 0.6, 1.0]:                 # m
            for mph in [15, 25, 35, 45]:
                v = mph * 0.44704                      # m/s
                for a in angles:
                    f.write(f"pothole {depth} {length} {v:.3f} {a}\n")

with open('cases_rig.txt', 'w') as f:
    for depth in [0.004, 0.008, 0.012, 0.016, 0.020]:  # m
        for length in [0.04, 0.08, 0.12]:              # m
            for v in [1.5, 2.4, 3.5]:                  # m/s
                for a in angles:
                    f.write(f"pothole {depth} {length} {v} {a}\n")
    for height in [0.008, 0.012, 0.016]:               # step-up "curb", m
        for v in [1.9, 2.4, 2.7]:
            for a in angles:
                f.write(f"step {height} 0 {v} {a}\n")
