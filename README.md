# RecessLock simulation

Physics simulation for **RecessLock**, a suspension that tilts the wheel's travel path back
just before a pothole edge (to 0°, 18°, 28° or 36°) and locks it straight (0°) the rest of the time,
including whenever the car is braking.

It answers one question: **how much does tilting the wheel's path soften a pothole hit,
and is picking the angle per pothole better than a normal suspension, Bose's small fixed tilt,
or always staying tilted?**

## What the model includes

Side view of one wheel (a "quarter car"), car moving forward:

- **Car body** (sprung mass). On the test rig the body rides on rails, so it can't move up and down.
  In the real-car version it can.
- **Wheel and tire.** The tire is a stiff spring that touches the road at the flat surface, the pothole
  walls and the sharp edges. It includes tire grip (friction) and wheel spin.
- **The fork.** The wheel slides along a straight path tilted back by the fork angle, with a spring,
  a damper and bump stops. The angle stays locked during each run.
- **Road.** A pothole (drop in, flat floor, far edge) or a step up (curb).

Every run records the peak force the car body feels from the wheel (backward, up-down and total),
the peak force on the tire, and whether the suspension bottomed out.

## Settings compared

| Name | What it means |
|---|---|
| Normal suspension | Wheel path straight up and down (0°) |
| Bose-style 1-5° | Small fixed tilt like Bose patent US 7,427,072 (best of 1-5° per case) |
| Always 18° / 28° / 36° | Tilted the same amount for every pothole |
| RecessLock math rule | Picks the notch closest to arccos((R - h) / R), where h is how far the wheel can drop |
| RecessLock best notch | The best of the 4 notches for that pothole (upper limit for a smart controller) |

## Main results vs a rigid suspension (averages, % less force)

See the update below: a rigid baseline overstates the benefit.

| Design | Real car: total hit | Real car: backward hit | Test rig: total hit |
|---|---|---|---|
| RecessLock (best notch) | 30% | 54% | 27% |
| RecessLock (math rule) | 24% | 50% | 19% |
| Always 36° | 25% | 60% | 7% |
| Always 18° | 17% | 30% | 22% |
| Bose-style 1-5° | 5% | 7% | 9% |

Real car: 48 cases (4 depths x 3 lengths x 4 speeds, 15-45 mph). Test rig: 54 cases (potholes and curbs).

Things to know:
- The hit on the tire/rim only drops about 12% (real car). The main benefit is less backward slam into the suspension and body.
- Every tilted setting makes the up-down jolt somewhat bigger.
- Big fixed angles can bottom out the suspension on deep potholes at low speed.
- Braking is not simulated here. A rough estimate: at 28°, a hard stop would push a real car's front wheel back about 83 mm along the fork and bottom it out. That's why RecessLock locks at 0° while braking.

## Update: compared against a realistic passive suspension

The results above use a normal suspension that is **perfectly rigid front to back**. Real cars aren't:
rubber bushings let the wheel give backward on a hit (typical stiffness about 300-1000 N/mm at the wheel center).
The simulator now has an optional fore-aft bushing at the fork mount (`kb`, `cb` columns in sweep mode).
`scripts/analyze_bushing.py` compares RecessLock and a passive suspension that both have the same bushing.

Real car, 48 potholes, average % less force with RecessLock (best notch) than the passive suspension:

| Bushing stiffness | Passive vs rigid (total hit) | RecessLock: backward hit | RecessLock: total hit | RecessLock: total hit vs best passive geometry (-3/0/+3°) | RecessLock: up-down jolt |
|---|---|---|---|---|---|
| 300 N/mm (soft, comfort car) | 47% less | 33% less | 11% less | 6% less | 3% worse |
| 600 N/mm | 38% less | 38% less | 16% less | 8% less | 8% worse |
| 1000 N/mm (stiff, sporty car) | 28% less | 47% less | 20% less | 14% less | 16% worse |

**Bottom line:** most of the benefit in the rigid comparison comes from letting the wheel give backward at all,
which ordinary bushings already do. Against a realistic suspension, RecessLock's extra benefit on the total hit is
about 6-20%, larger on stiff (sporty) suspensions, with a somewhat bigger up-down jolt and almost no change in tire force.
Full numbers: `results/averages_vs_realistic_passive.txt`.

## Check against the earlier simulation

For a 12 mm step at 2.4 m/s on the rig, the normal suspension matches the earlier simulation (102 N backward).
This model predicts smaller gains when tilted (28°: about 55% less backward force instead of 74%),
because it includes tire grip and wheel spin.

## Limits

2D, one wheel, typical (not measured) car values, tire touching a sharp edge at a point (real tires wrap around
edges, which softens hits), no body pitch. Treat the numbers as predictions for the physical tests to confirm.

## How to run it

Needs gcc and Python 3 with pandas and numpy.

```bash
./run_all.sh
```

Single run, for example the real car, 50 mm deep and 0.6 m long pothole, 25 mph (11.18 m/s), fork at 28°:

```bash
gcc -O3 -o recess_sim src/recess_sim.c -lm
./recess_sim car pothole 0.05 0.6 11.18 28
```

## Files

- `src/recess_sim.c`: the simulator
- `scripts/make_cases.py`: list of pothole sizes, speeds and angles
- `scripts/analyze.py`: compares the settings and prints averages
- `scripts/make_readable.py`: writes the spreadsheets with plain-English column names
- `results/summary_real_car.csv`, `results/summary_rig.csv`: results you can open in a spreadsheet
- `results/raw_*.csv`: every single run (every angle from 0 to 45°)
