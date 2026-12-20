import pandas as pd, numpy as np, sys
pd.set_option('display.width', 220); pd.set_option('display.max_rows', 300)
NOTCH = [0,18,28,36]
REN = {'peak_back_N':'peak_back','peak_res_N':'peak_res','peak_up_N':'peak_up','peak_tire_N':'peak_tire'}
def analyze(df, R):
    df = df.rename(columns=REN)
    out = []
    for (road,d,L,v), g in df.groupby(['road','depth_m','length_m','speed_mps']):
        g = g.set_index('theta_deg')
        base = g.loc[0.0]
        bose_th = g.loc[1.0:5.0]['peak_res'].idxmin()
        if road == 'pothole':
            h_eff = d if L >= 2*R else min(d, R - np.sqrt(max(R*R-(L/2)**2,0)))
        else:
            h_eff = d
        th_geo = np.degrees(np.arccos((R-h_eff)/R))
        rule_th = min(NOTCH, key=lambda n: abs(n-th_geo))
        best_notch = min(NOTCH, key=lambda n: g.loc[float(n)]['peak_res'])
        best_cont = g['peak_res'].idxmin()
        row = dict(road=road, depth_mm=d*1000, length_m=L, speed=v, th_geo=round(th_geo,1), rule_notch=rule_th,
                   best_notch=best_notch, best_angle=best_cont, base_back=base.peak_back, base_res=base.peak_res,
                   base_up=base.peak_up, base_tire=base.peak_tire, base_bottom=base.bottomed)
        for name, th in [('bose',bose_th),('fix18',18),('fix28',28),('fix36',36),('rule',rule_th),('best',best_notch),('cont',best_cont)]:
            r = g.loc[float(th)]
            row[f'{name}_back'] = 100*(r.peak_back/base.peak_back-1)
            row[f'{name}_res'] = 100*(r.peak_res/base.peak_res-1)
            row[f'{name}_up'] = 100*(r.peak_up/max(base.peak_up,1e-9)-1)
            row[f'{name}_tire'] = 100*(r.peak_tire/base.peak_tire-1)
            row[f'{name}_bottom'] = r.bottomed
        out.append(row)
    return pd.DataFrame(out)

if __name__ == '__main__':
    car = pd.read_csv('results/raw_real_car.csv'); rig = pd.read_csv('results/raw_rig.csv')
    A = analyze(car, 0.32); B = analyze(rig, 0.065)
    A['mph'] = (A.speed/0.44704).round().astype(int)
    A.to_csv('results/strategy_table_real_car.csv', index=False); B.to_csv('results/strategy_table_rig.csv', index=False)
    S = ['bose','fix18','fix28','fix36','rule','best','cont']
    for name, D in [('REAL CAR', A), ('RIG potholes', B[B.road=='pothole']), ('RIG steps', B[B.road=='step'])]:
        print(f"=== {name}: mean % change vs normal 0° over {len(D)} cases (negative = better)")
        for k in ['back','res','up','tire']:
            print(f"  {k:5s}", {s: round(D[f'{s}_{k}'].mean(),1) for s in S})
        print("  bottomed:", {s: int(D[f'{s}_bottom'].sum()) for s in S}, "base:", int(D.base_bottom.sum()))
    print("\n=== car by speed: total frame force % change")
    print(A.groupby('mph')[['bose_res','fix18_res','fix36_res','rule_res','best_res']].mean().round(1))
    print("=== car by speed: backward force % change")
    print(A.groupby('mph')[['bose_back','fix18_back','fix36_back','rule_back','best_back']].mean().round(1))
    print("=== car by depth")
    print(A.groupby('depth_mm')[['best_res','best_back','best_up','best_tire','rule_res','fix36_res']].mean().round(1))
    print("=== car by length")
    print(A.groupby('length_m')[['best_res','best_back','best_up','best_tire','rule_res']].mean().round(1))
    print()
    print(A[['depth_mm','length_m','mph','th_geo','rule_notch','best_notch','best_angle','base_back','base_res','base_tire','best_back','best_res','best_up','best_tire','rule_res','fix36_res','bose_res']].round(1).to_string())
