"""Turns results/strategy_table_*.csv into spreadsheets with plain-English column names.

"% less" columns: how much smaller the force is than a normal (0 deg) suspension.
Higher is better; a negative number means the force got bigger (worse).
"""
import pandas as pd

def less(x):
    return (-x).round(1)

def yes_no(x):
    return x.map({1: 'Yes', 0: 'No'})

def build(D, scale):
    o = pd.DataFrame()
    if scale == 'rig':
        o['Edge type'] = D.road.map({'pothole': 'Pothole', 'step': 'Step up (curb)'})
        o['Depth or height (mm)'] = D.depth_mm.round(0).astype(int)
        o['Pothole length (mm)'] = [int(round(l * 1000)) if r == 'pothole' else '' for l, r in zip(D.length_m, D.road)]
        o['Speed (m/s)'] = D.speed.round(1)
    else:
        o['Pothole depth (mm)'] = D.depth_mm.round(0).astype(int)
        o['Pothole length (m)'] = D.length_m
        o['Speed (mph)'] = (D.speed / 0.44704).round().astype(int)
    o['Normal suspension: backward hit (N)'] = D.base_back.round(0).astype(int)
    o['Normal suspension: total hit (N)'] = D.base_res.round(0).astype(int)
    o['Normal suspension: hit on tire (N)'] = D.base_tire.round(0).astype(int)
    o['Angle the math rule picks'] = D.rule_notch.astype(str) + '°'
    o['Best of the 4 notches'] = D.best_notch.astype(str) + '°'
    o['RecessLock best notch: % less backward hit'] = less(D.best_back)
    o['RecessLock best notch: % less total hit'] = less(D.best_res)
    o['RecessLock best notch: % less up-down jolt'] = less(D.best_up)
    o['RecessLock best notch: % less tire hit'] = less(D.best_tire)
    o['RecessLock math rule: % less total hit'] = less(D.rule_res)
    o['Always 18°: % less total hit'] = less(D.fix18_res)
    o['Always 36°: % less total hit'] = less(D.fix36_res)
    o['Bose-style 1-5°: % less total hit'] = less(D.bose_res)
    o['Bottomed out? (RecessLock best notch)'] = yes_no(D.best_bottom)
    o['Bottomed out? (always 36°)'] = yes_no(D.fix36_bottom)
    return o

if __name__ == '__main__':
    car = build(pd.read_csv('results/strategy_table_real_car.csv'), 'car')
    rig = build(pd.read_csv('results/strategy_table_rig.csv'), 'rig')
    car.sort_values(['Pothole depth (mm)', 'Pothole length (m)', 'Speed (mph)']).to_csv('results/summary_real_car.csv', index=False)
    rig.sort_values(['Edge type', 'Depth or height (mm)', 'Speed (m/s)']).to_csv('results/summary_rig.csv', index=False)
    print('wrote results/summary_real_car.csv and results/summary_rig.csv')
