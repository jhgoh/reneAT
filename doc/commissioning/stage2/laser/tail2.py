import json, numpy as np, prd
from concurrent.futures import ProcessPoolExecutor
from tail import one
if __name__ == "__main__":
    led = [3596, 3614, 3645, 3646, 3647, 3648, 3649, 3650, 3651, 3652, 3741, 3742, 3743, 3745]
    cruns = [2310, 2311, 2312, 2313, 2314, 2315, 2316, 2317, 2318, 2319, 2320, 2356, 2357, 2358, 2359, 2360, 2361, 2362, 2363, 2364, 2365, 2366, 2367, 2368, 2369, 2370]
    jobs = {"L_dark": [(f, +1, 20, 225) for r in led for f in prd.run_files(r)[:6]],
            "C_dark_lo": [(f, +1, 20, 220) for r in cruns if r in (2310, 2311, 2312, 2313, 2366, 2367, 2368, 2369, 2370, 2314) for f in prd.run_files(r)],
            "C_dark_hi": [(f, +1, 20, 220) for r in cruns if r in (2316, 2317, 2318, 2319, 2320, 2356, 2357, 2358, 2359, 2360, 2361, 2362, 2363, 2364) for f in prd.run_files(r)]}
    res = {}
    with ProcessPoolExecutor(32) as ex:
        for key, J in jobs.items():
            outs = list(ex.map(one, J))
            for c in (0, 1):
                s = sum(o[c][0] for o in outs); sn = sum(o[c][1] for o in outs); n = sum(o[c][2] for o in outs)
                res[f"{key}{c}"] = {"mean_raw": (s / max(n, 1)).tolist(), "mean_norm": (sn / max(n, 1)).tolist(), "n": int(n)}
                print(key, c, n, len(J))
    json.dump(res, open("tail2.json", "w"))
