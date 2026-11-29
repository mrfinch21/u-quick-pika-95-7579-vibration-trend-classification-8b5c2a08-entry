"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per .in file in MAKEFUN_INPUT_DIR (default /input):
{"timestamps": [...], "values": [...]} and writes one UTF-8 JSON line per
case to MAKEFUN_OUTPUT_DIR (default /output) with the same stem:
{"label": <one of the five labels>, "onset_time": <number|null>}.

Pipeline (stdlib only, deterministic):
  1. Detect low "floor" readings logged during inactive periods: a
     2-means split of the log values with a clear valley between the
     clusters, confirmed by the low cluster's time pattern (interleaved
     readings, a dip block with the same level on both sides, or a
     start/end block far below the active level and sparsely sampled).
  2. Drop isolated sensor glitches (readings far from a short rolling
     median); their timestamps still count for the data-sufficiency rules.
  3. Apply the insufficiency rules A/B/C.
  4. Look for a spike-and-recovery pattern in time-binned medians.
  5. Scan the binned medians for a change point (constant+constant for a
     step, constant+linear for a rise) and require a significant, sizeable
     shift of the early vs late level.
  6. Tell a sustained rise from a step by whether the post-onset level
     keeps climbing to the end; estimate onset from the change point
     (line crossing for a rise, first sustained departure for a step).
"""

import json
import math
import os

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

CHANGE_LABELS = ("sustained_rise", "step_stable", "spike_recovery")


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mad_sigma(xs, med=None):
    if not xs:
        return 0.0
    if med is None:
        med = median(xs)
    return 1.4826 * median([abs(x - med) for x in xs])


def rolling_median(vals, win=5):
    n = len(vals)
    half = win // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(vals[lo:hi]))
    return out


def two_means(xs):
    """1D 2-means on xs; returns (low, high) index sets and centers."""
    n = len(xs)
    s = sorted(xs)
    c_lo = s[max(0, n // 10)]
    c_hi = s[min(n - 1, (9 * n) // 10)]
    if c_hi <= c_lo:
        return None
    for _ in range(50):
        lo = [x for x in xs if abs(x - c_lo) <= abs(x - c_hi)]
        hi = [x for x in xs if abs(x - c_lo) > abs(x - c_hi)]
        if not lo or not hi:
            return None
        n_lo = sum(lo) / len(lo)
        n_hi = sum(hi) / len(hi)
        if abs(n_lo - c_lo) < 1e-12 and abs(n_hi - c_hi) < 1e-12:
            break
        c_lo, c_hi = n_lo, n_hi
    boundary = 0.5 * (c_lo + c_hi)
    low = [i for i, x in enumerate(xs) if x < boundary]
    high = [i for i, x in enumerate(xs) if x >= boundary]
    return low, high, c_lo, c_hi


def detect_floor(ts, vs):
    """Return a boolean mask of floor (inactive-period) readings."""
    n = len(vs)
    if n < 4 or min(vs) <= 0:
        return [False] * n
    lvs = [math.log(v) for v in vs]
    split = two_means(lvs)
    if split is None:
        return [False] * n
    low, high, c_lo, c_hi = split
    if not low or not high or len(low) > 0.6 * n:
        return [False] * n
    # The two clusters must be well separated (a clear valley) ...
    if c_hi - c_lo < 0.45:
        return [False] * n
    # ... but a 2-means split can swallow a whole low baseline together
    # with the floor (a big step with scattered floor readings): if the
    # low cluster itself holds a large internal gap, only the part below
    # that gap is floor and the rest rejoins the active readings.
    low_sorted = sorted(low, key=lambda i: vs[i])
    for j in range(len(low_sorted) - 1):
        a, b = vs[low_sorted[j]], vs[low_sorted[j + 1]]
        if a > 0 and b / a >= 2.5:
            keep = set(low_sorted[: j + 1])
            high = high + [i for i in low if i not in keep]
            low = [i for i in low if i in keep]
            break
    if not low or not high or len(low) > 0.6 * n:
        return [False] * n
    f_max = max(vs[i] for i in low)
    a_min = min(vs[i] for i in high)
    if a_min / f_max < 1.4:
        return [False] * n
    mask = [False] * n
    for i in low:
        mask[i] = True
    f_ts = [ts[i] for i in low]
    a_ts = [ts[i] for i in high]
    span = ts[-1] - ts[0]
    overlap = min(max(f_ts), max(a_ts)) - max(min(f_ts), min(a_ts))
    if span > 0 and overlap > 0.25 * span:
        return mask  # floor readings interleaved through the series
    # A single dip block with the same active level on both sides?
    before = [vs[i] for i in high if ts[i] < min(f_ts)]
    after = [vs[i] for i in high if ts[i] > max(f_ts)]
    if before and after:
        b, a = median(before), median(after)
        if b > 0 and a > 0 and 0.7 < a / b < 1.4:
            return mask
    # Otherwise (start/end block): floor only if far below the active
    # level AND sparsely sampled or spanning most of the series.
    med_f = median([vs[i] for i in low])
    med_a = median([vs[i] for i in high])
    ratio = (med_a / med_f) if med_f > 0 else float("inf")
    f_span = (max(f_ts) - min(f_ts)) if len(f_ts) > 1 else 0.0
    a_span = (max(a_ts) - min(a_ts)) if len(a_ts) > 1 else 0.0
    dens_f = len(f_ts) / f_span if f_span > 0 else float("inf")
    dens_a = len(a_ts) / a_span if a_span > 0 else float("inf")
    sparse = dens_a > 0 and dens_f < 0.5 * dens_a
    wide = span > 0 and f_span > 0.6 * span
    if ratio > 8.0 and (sparse or wide):
        return mask
    return [False] * n


def drop_glitches(vs, win=5, factor=3.0):
    """Boolean mask of isolated glitch readings (rolling-median outliers)."""
    n = len(vs)
    if n < 3:
        return [False] * n
    rm = rolling_median(vs, win)
    out = []
    for v, m in zip(vs, rm):
        if m > 0 and (v > factor * m or v < m / factor):
            out.append(True)
        else:
            out.append(False)
    return out


def noise_sigma(lvs):
    """Robust noise scale of log values, immune to the trend itself:
    the larger of the first-difference MAD and a quarter of the overall
    MAD (the latter guards against smooth wandering baselines)."""
    if len(lvs) < 3:
        return 1e-6
    diffs = [lvs[i + 1] - lvs[i] for i in range(len(lvs) - 1)]
    s_diff = mad_sigma(diffs) / math.sqrt(2.0)
    s_all = mad_sigma(lvs) / 4.0
    return max(s_diff, s_all, 1e-6)


def time_bins(ts, vs, nbins=10):
    """Equal-time bins; returns [(t_start, t_end, t_med, value_med, count)]
    (count>=2). Bins with too few readings are dropped, so the list index
    is not the time-bin index -- use t_start/t_end to place a boundary."""
    if not ts:
        return []
    t0, t1 = ts[0], ts[-1]
    span = t1 - t0
    if span <= 0:
        return [(t0, t0, t0, median(vs), len(vs))]
    width = span / nbins
    bins = []
    for b in range(nbins):
        lo = t0 + b * width
        hi = t0 + (b + 1) * width
        idx = [i for i, t in enumerate(ts)
               if lo <= t < hi or (b == nbins - 1 and t == hi)]
        if len(idx) >= 2:
            bins.append((lo, hi, median([ts[i] for i in idx]),
                         median([vs[i] for i in idx]), len(idx)))
    return bins


def _sse_const(ys):
    if not ys:
        return 0.0
    m = sum(ys) / len(ys)
    return sum((y - m) ** 2 for y in ys)


def _sse_line(xs, ys):
    n = len(xs)
    if n < 2:
        return _sse_const(ys)
    sx = sum(xs)
    sy = sum(ys)
    sxx = sum(x * x for x in xs)
    sxy = sum(x * y for x, y in zip(xs, ys))
    den = n * sxx - sx * sx
    if abs(den) < 1e-12:
        return _sse_const(ys)
    beta = (n * sxy - sx * sy) / den
    alpha = (sy - beta * sx) / n
    return sum((y - alpha - beta * x) ** 2 for x, y in zip(xs, ys))


def scan_bins(bins):
    """Change-point scan on binned medians (value space).

    Tries constant+constant (step) and constant+linear (rise) after every
    bin boundary with >=2 bins before and >=2 bins after (linear needs
    >=3 after). Returns (boundary_index, model, sse1, sse0) or None.
    """
    m = len(bins)
    if m < 4:
        return None
    ys = [b[3] for b in bins]
    xs = [b[2] for b in bins]
    sse0 = _sse_const(ys)
    best = None
    for k in range(2, m - 1):
        before = ys[:k]
        after = ys[k:]
        s_step = _sse_const(before) + _sse_const(after)
        if best is None or s_step < best[2]:
            best = (k, "step", s_step, sse0)
        if len(after) >= 3:
            s_rise = _sse_const(before) + _sse_line(xs[k:], after)
            if s_rise < best[2]:
                best = (k, "rise", s_rise, sse0)
    return best


def classify(ts, vs):
    n = len(vs)
    if n == 0:
        return "insufficient_data", None
    floor = detect_floor(ts, vs)
    # Active readings (glitches still count as active for rules A/B).
    a_idx = [i for i in range(n) if not floor[i]]
    if len(a_idx) < 15:
        return "insufficient_data", None
    a_ts = [ts[i] for i in a_idx]
    if a_ts[-1] - a_ts[0] < 14.0:
        return "insufficient_data", None
    a_vs = [vs[i] for i in a_idx]
    glitch = drop_glitches(a_vs)
    c_idx = [j for j in range(len(a_idx)) if not glitch[j]]
    if len(c_idx) < 10:
        return "insufficient_data", None
    c_ts = [a_ts[j] for j in c_idx]
    c_vs = [a_vs[j] for j in c_idx]
    lvs = [math.log(v) if v > 0 else math.log(1e-12) for v in c_vs]
    sigma = noise_sigma(lvs)
    span = c_ts[-1] - c_ts[0]

    def level_in(t_lo, t_hi):
        seg = [lv for t, lv in zip(c_ts, lvs) if t_lo <= t <= t_hi]
        return median(seg) if seg else None

    l_early = level_in(c_ts[0], c_ts[0] + 0.20 * span)
    l_late = level_in(c_ts[-1] - 0.20 * span, c_ts[-1])
    if l_early is None or l_late is None:
        return "no_change", None
    bins = time_bins(c_ts, c_vs)
    # --- spike check on binned medians -------------------------------
    if bins:
        peak = max(b[3] for b in bins)
        if (peak / math.exp(l_early) >= 1.5
                and math.exp(l_late) / math.exp(l_early) <= 1.35):
            thr = l_early + 0.5 * (math.log(peak) - l_early)
            elev = [(t, lv) for t, lv in zip(c_ts, lvs) if lv > thr]
            if len(elev) >= 4 and elev[-1][0] - elev[0][0] >= 2.5:
                e0 = elev[0][0]
                j = c_ts.index(e0)
                prev_t = c_ts[j - 1] if j > 0 else e0
                return "spike_recovery", 0.5 * (prev_t + e0)
    # --- change-point scan on the binned medians ----------------------
    found = scan_bins(bins)
    if found is not None:
        k, model, sse1, sse0 = found
        # The change sits between the last "before" bin and the first
        # "after" bin; raw_k is the first reading at/after the first
        # after-bin's start, and the onset search starts at the last
        # before-bin's start (a ramp can begin a bin early).
        bound_t = bins[k][0]
        search_t = bins[k - 1][0]
        raw_k = next((j for j, t in enumerate(c_ts) if t >= bound_t), len(c_ts))
        pre = lvs[:raw_k]
        post = lvs[raw_k:]
        if (len(pre) >= 6 and len(post) >= 7
                and c_ts[raw_k - 1] - c_ts[0] >= 10.0
                and c_ts[-1] - c_ts[raw_k] >= 14.0):
            # Shift from the bin medians (robust to the raw readings'
            # slow wander); significance from the raw counts.
            shift = (median([math.log(b[3]) for b in bins[k:]])
                     - median([math.log(b[3]) for b in bins[:k]]))
            se = 1.253 * sigma * math.sqrt(1.0 / len(pre) + 1.0 / len(post))
            if sse0 > 0 and sse1 < 0.72 * sse0 and abs(shift) > max(0.14, 4.0 * se):
                if shift > 0:
                    pre_level = math.exp(median(pre))
                    # Sustained rise or step? Fit the post-onset line
                    # (value space) and see whether the level keeps
                    # climbing to the end.
                    pt = c_ts[raw_k:]
                    py = c_vs[raw_k:]
                    m = len(pt)
                    sx = sum(pt)
                    sy = sum(py)
                    sxx = sum(t * t for t in pt)
                    sxy = sum(t * y for t, y in zip(pt, py))
                    den = m * sxx - sx * sx
                    beta = (m * sxy - sx * sy) / den if abs(den) > 1e-12 else 0.0
                    alpha = (sy - beta * sx) / m if m else 0.0
                    pspan = pt[-1] - pt[0]
                    late_seg = [y for t, y in zip(pt, py)
                                if t >= pt[-1] - 0.20 * pspan]
                    mid_seg = [y for t, y in zip(pt, py)
                               if pt[0] + 0.40 * pspan <= t <= pt[0] + 0.60 * pspan]
                    rise_amount = beta * pspan
                    still_rising = bool(
                        late_seg and mid_seg
                        and math.log(median(late_seg) / median(mid_seg)) > 0.10)
                    if rise_amount > 0.20 * pre_level and still_rising:
                        # Rise: onset where the EARLY post-onset line
                        # (first 40% of the post-onset span -- the local
                        # slope near the start) crosses the pre level.
                        # A whole-span line is dragged late by an
                        # accelerating rise.
                        ew = [(t, y) for t, y in zip(pt, py)
                              if t <= pt[0] + 0.40 * pspan]
                        onset = None
                        if len(ew) >= 4:
                            ex = [t for t, y in ew]
                            ey = [y for t, y in ew]
                            m2 = len(ex)
                            sx2 = sum(ex)
                            sy2 = sum(ey)
                            sxx2 = sum(t * t for t in ex)
                            sxy2 = sum(t * y for t, y in ew)
                            den2 = m2 * sxx2 - sx2 * sx2
                            b2 = ((m2 * sxy2 - sx2 * sy2) / den2
                                  if abs(den2) > 1e-12 else 0.0)
                            a2 = (sy2 - b2 * sx2) / m2 if m2 else 0.0
                            if b2 > 0:
                                t_cross = (pre_level - a2) / b2
                                onset = min(max(t_cross, search_t),
                                            c_ts[raw_k])
                        if onset is None:
                            onset = 0.5 * (c_ts[raw_k - 1] + c_ts[raw_k])
                        return "sustained_rise", onset
                    # Step: first sustained departure from the pre level.
                    sig_v = max(0.10 * pre_level, 3.0 * sigma * pre_level)
                    thr_v = pre_level + sig_v
                    onset = None
                    start = next((j for j, t in enumerate(c_ts) if t >= search_t), 0)
                    for j in range(start, len(c_vs) - 1):
                        if c_vs[j] > thr_v and c_vs[j + 1] > thr_v:
                            onset = 0.5 * (c_ts[j - 1] + c_ts[j]) if j > 0 else c_ts[j]
                            break
                    if onset is None:
                        onset = 0.5 * (c_ts[raw_k - 1] + c_ts[raw_k])
                    return "step_stable", onset
                return "no_change", None
    else:
        # Too few bins (long gaps): compare early vs late levels only.
        shift = l_late - l_early
        if abs(shift) > 0.14:
            mid = 0.5 * (c_ts[0] + c_ts[-1])
            return "step_stable", mid
    # --- rule C: a clear upward departure only at the very end --------
    thr = l_early + max(0.14, 3.0 * sigma)
    sm = rolling_median(lvs, 5)
    tail_start = None
    for j in range(len(lvs) - 1, -1, -1):
        if sm[j] > thr:
            tail_start = j
        else:
            break
    if tail_start is not None:
        elev = [(c_ts[j], lvs[j]) for j in range(tail_start, len(lvs)) if lvs[j] > thr]
        if len(elev) >= 2:
            first_e = elev[0][0]
            pre_t = c_ts[tail_start - 1] if tail_start > 0 else c_ts[0]
            tail_time = c_ts[-1] - 0.5 * (pre_t + first_e)
            if tail_time < 7.0:
                return "insufficient_data", None
            if c_ts[-1] - first_e < 14.0:
                return "insufficient_data", None
    return "no_change", None


def process_case(data):
    ts = [float(x) for x in data["timestamps"]]
    vs = [float(x) for x in data["values"]]
    label, onset = classify(ts, vs)
    if label not in CHANGE_LABELS:
        onset = None
    elif onset is not None:
        onset = min(max(onset, ts[0]), ts[-1])
        onset = round(onset, 4)
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        result = process_case(data)
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
