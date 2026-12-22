"""Compares RecessLock against a realistic passive suspension that has fore-aft bushing give.

For each pothole and each bushing stiffness:
  passive   = fixed geometry 0 deg (also reports the best of -3/0/+3 deg, generous to passive)
  recesslock = best of the 4 notches (0/18/28/36) with the SAME bushing
Numbers are % less force than the passive suspension (higher = better for RecessLock).
"""
import pandas as pd, numpy as np, sys
pd.set_option('display.width', 220)
NOTCH = [0.0, 18.0, 28.0, 36.0]
REN = {'peak_back_N':'back','peak_res_N':'res','peak_up_N':'up','peak_tire_N':'tire'}

def table(path, label, unit_div, unit):
    df = pd.read_csv(path).rename(columns=REN)
    rows = []
    for key, g in df.groupby(['road','depth_m','length_m','speed_mps','kb_N_per_m']):
        g = g.set_index('theta_deg')
        p0 = g.loc[0.0]
        pbest = g.loc[[-3.0, 0.0, 3.0]].sort_values('res').iloc[0]
        rl_th = min(NOTCH, key=lambda t: g.loc[t]['res'])
        rl = g.loc[rl_th]
        rows.append(dict(kb=key[4], back_vs_p0=100*(1-rl.back/p0.back), res_vs_p0=100*(1-rl.res/p0.res),
                         up_vs_p0=100*(1-rl.up/max(p0.up,1e-9)), tire_vs_p0=100*(1-rl.tire/p0.tire),
                         res_vs_pbest=100*(1-rl.res/pbest.res), back_vs_pbest=100*(1-rl.back/pbest.back),
                         rl_notch=rl_th, p0_res=p0.res, p0_back=p0.back, rl_bottom=rl.bottomed, p0_bottom=p0.bottomed,
                         p0_xb_mm=1000*p0.max_bushing_m))
    R = pd.DataFrame(rows)
    rigid0 = R[R.kb==0].p0_res.mean()
    out = R.groupby('kb').agg(passive_total_hit=('p0_res','mean'), passive_back=('p0_back','mean'),
                              RL_less_back=('back_vs_p0','mean'), RL_less_total=('res_vs_p0','mean'),
                              RL_less_updown=('up_vs_p0','mean'), RL_less_tire=('tire_vs_p0','mean'),
                              RL_less_total_vs_best_passive=('res_vs_pbest','mean'),
                              share_RL_picks_0deg=('rl_notch', lambda s: 100*np.mean(s==0)),
                              bushing_give_mm=('p0_xb_mm','mean')).reset_index()
    out['passive_total_vs_rigid_%less'] = 100*(1-out.passive_total_hit/rigid0)
    out['kb'] = (out.kb/unit_div).round(0).astype(int).astype(str) + unit
    print(f"=== {label}")
    print(out.round(1).to_string(index=False)); print()
    return R

if __name__ == '__main__':
    table('results/raw_bushing_real_car.csv', 'REAL CAR (48 potholes); bushing stiffness in N/mm (0 = rigid, our old baseline)', 1000, ' N/mm')
    table('results/raw_bushing_rig.csv', 'TEST RIG (54 cases); bushing stiffness in N/m', 1, ' N/m')
