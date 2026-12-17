"""Cumulative shares roll forward. Charge wall time against the reserve too."""
def remaining(cfg,state,step):
    shares = cfg['budget_shares']
    order = list(shares)
    cap = sum(shares[k] for k in order[:order.index(step)+1]) if step in order else 1.
    cap *= 1-cfg['finaliser_reserve']
    used = state['budget']
    wall = cfg['budget_wall_hours']*cap-used['wall_hours_used']
    core = cfg['budget_core_hours']*cap-used['core_hours_used']
    # Assume all logical processors are busy when converting CPU headroom to time.
    import os
    return max(0,min(wall,core/(os.cpu_count() or 1))*3600)
