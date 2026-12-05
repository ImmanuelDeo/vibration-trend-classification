#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line ({timestamps, values}) per .in file in MAKEFUN_INPUT_DIR and
writes {label, onset_time} to the matching .out file in MAKEFUN_OUTPUT_DIR.

Python 3.13 standard library only.
"""
import json
import os
import sys

INSUFFICIENT = "insufficient_data"
NO_CHANGE = "no_change"
RISE = "sustained_rise"
STEP = "step_stable"
SPIKE = "spike_recovery"

MAX_SPLITS = 240  # candidate change points tried per series
TAIL_MAX = 5      # longest elevated tail rule C considers
PRE_MIN = 8       # active readings required before an onset to trust a baseline


def median(xs):
    ys = sorted(xs)
    n = len(ys)
    if n == 0:
        return 0.0
    return ys[n // 2] if n % 2 else 0.5 * (ys[n // 2 - 1] + ys[n // 2])


def robust_scale(ys):
    """MAD of a series, floored so tiny amplitudes still judge."""
    med = median(ys)
    mad = median([abs(y - med) for y in ys])
    return max(mad, abs(med) * 0.02, 1e-12)


def prefix(xs, ys):
    """Running sums so any segment's moments cost O(1)."""
    acc = [(0, 0.0, 0.0, 0.0, 0.0, 0.0)]
    for x, y in zip(xs, ys):
        p = acc[-1]
        acc.append((p[0] + 1, p[1] + x, p[2] + y, p[3] + x * x, p[4] + x * y,
                    p[5] + y * y))
    return acc


def seg_sums(P, i, j):
    a, b = P[i], P[j]
    return (b[0] - a[0], b[1] - a[1], b[2] - a[2], b[3] - a[3], b[4] - a[4],
            b[5] - a[5])


def flat_rss(s):
    n, sx, sy, sxx, sxy, syy = s
    return syy - sy * sy / n


def lin_rss(s):
    n, sx, sy, sxx, sxy, syy = s
    den = n * sxx - sx * sx
    if den <= 1e-12:
        return flat_rss(s), None
    return syy - (sxy - sx * sy / n) ** 2 / den, ((n * sxy - sx * sy) / den)


class Seg:
    __slots__ = ("n", "t0", "t1", "span", "level", "slope", "rss", "rms", "mad",
                 "first", "last", "vmin", "vmax")


def make_seg(xs, ys, P, i, j):
    s = seg_sums(P, i, j)
    n, sx, sy = s[0], s[1], s[2]
    seg = Seg()
    seg.n = n
    seg.t0 = xs[i]
    seg.t1 = xs[j - 1]
    seg.span = xs[j - 1] - xs[i]
    seg.first = ys[i]
    seg.last = ys[j - 1]
    seg.vmin = min(ys[i:j])
    seg.vmax = max(ys[i:j])
    med = median(ys[i:j])
    seg.mad = median([abs(y - med) for y in ys[i:j]])
    rss_flat = flat_rss(s)
    rlin, slope = lin_rss(s)
    if slope is not None and rlin < rss_flat * (n / (n + 2.0)) ** 2:
        seg.slope = slope
        seg.level = sy / n + slope * ((seg.t0 + seg.t1) / 2.0 - sx / n)
        seg.rss = rlin
    else:
        seg.slope = 0.0
        seg.level = sy / n
        seg.rss = rss_flat
    seg.rms = (seg.rss / n) ** 0.5 if n else 0.0
    return seg


def detect_floors(vs):
    """Inactive periods log low floor readings: a low cluster kept below a wide
    multiplicative gap from every reading above it."""
    n = len(vs)
    pos = sorted(v for v in vs if v > 0)
    if n < 6 or len(pos) < 6:
        return [False] * n
    split, gap = -1, 0.0
    for i in range(1, len(pos)):
        g = pos[i] / pos[i - 1]
        if g > gap:
            gap, split = g, i
    if split < 3 or len(pos) - split < 6 or gap < 5.0:
        return [False] * n
    floor_hi = 0.5 * (pos[split - 1] + pos[split])
    flags = [v < floor_hi for v in vs]
    kept = sum(1 for f in flags if not f)
    if kept < 6 or kept < 0.4 * n:
        return [False] * n
    return flags


def detect_glitches(vs):
    """Isolated single-reading excursions against two close neighbours."""
    n = len(vs)
    flags = [False] * n
    if n < 5:
        return flags
    for i in range(1, n - 1):
        a, b, c = vs[i - 1], vs[i], vs[i + 1]
        base = 0.5 * (a + c)
        if base <= 0:
            base = median(vs[max(0, i - 6):i + 7]) or 1e-12
        ratio = b / base
        inv = base / b if b > 0 else 1e9
        if (ratio > 3.5 or inv > 3.5) and abs(a - c) <= 0.6 * abs(b - base):
            flags[i] = True
    return flags


def clean(ts, vs):
    floors = detect_floors(vs)
    ats = [t for t, f in zip(ts, floors) if not f]
    avs = [v for v, f in zip(vs, floors) if not f]
    glitches = detect_glitches(avs)
    keep = [i for i, g in enumerate(glitches) if not g]
    return ats, avs, [ats[i] for i in keep], [avs[i] for i in keep]


def confirmed(pre, post, overall_span):
    return (
        overall_span >= 14.0
        and pre.n >= 6 and pre.span >= 10.0
        and post.n >= 7 and post.span >= 14.0
    )


def mode_of(ys):
    """Most common value on a coarse grid — the plateau the series rests on."""
    counts = {}
    for y in ys:
        key = round(y * 20) / 20.0
        counts[key] = counts.get(key, 0) + 1
    return max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]


def label_of(pre, post, cvs, k):
    """Label a confirmed change against the plateau the early series rests on."""
    base = mode_of(cvs[:k])
    noise = max(pre.mad, abs(base) * 0.02, 1e-12)
    lift = post.level - base
    # a shift this small is drift, not a labelled change
    if lift <= 4.0 * noise or lift <= 0.10 * abs(base):
        return None
    post_range = post.vmax - post.vmin
    # a wide-swinging post segment that peaks then falls back is a spike
    if post_range > 1.5 * lift and post.last < post.vmax - 2.0 * noise:
        return SPIKE
    # the series keeps climbing to the end
    if post.slope > 0 or post.last > post.level + 2.0 * noise:
        return RISE
    # a tight new plateau above the baseline is a step
    if post_range < lift and sustained_above(cvs, k, noise):
        return STEP
    return None


def sustained_above(cvs, k, scale, need=3):
    """Consecutive readings above the threshold straight after the split."""
    thr = 2.0 * scale
    run = 0
    for v in cvs[k:k + need + 2]:
        if v > thr:
            run += 1
        else:
            break
    return run >= need


def climb_onset(cts, cvs, pre, post, k):
    """Start of the climb to a spike's peak: first sustained crossing of the
    halfway level between the baseline and the peak."""
    n = len(cvs)
    peak_i = max(range(k, n), key=lambda i: cvs[i])
    half = pre.level + 0.5 * (cvs[peak_i] - pre.level)
    need = 3
    last_below = k - 1
    for i in range(k, peak_i):
        if cvs[i] < half:
            last_below = i
    for i in range(last_below + 1, peak_i):
        if cvs[i] >= half and all(cvs[j] >= half
                                  for j in range(i, min(peak_i + 1, i + need))):
            return 0.5 * (cts[i - 1] + cts[i])
    return 0.5 * (cts[peak_i - 1] + cts[peak_i])


def depart_onset(cts, cvs, pre, k):
    """Midpoint bracketing where the elevation run that reaches the split began:
    scan back from the split through the elevated readings, stopping at the last
    reading still resting on the pre-change plateau."""
    base = mode_of(cvs[:k])
    noise = max(pre.mad, abs(base) * 0.02, 1e-12)
    thr = base + 2.0 * noise
    i = k - 1
    while i > 0 and cvs[i] > thr:
        i -= 1
    return 0.5 * (cts[i] + cts[i + 1])


def rise_onset(cts, cvs, pre, k):
    """For a rise the departure is measured against the series' starting level
    (the median of its first readings), so the walk back from the split finds
    where the sustained climb off that start begins."""
    start = median(cvs[:max(4, k // 2)])
    scale = max(robust_scale(cvs[:max(4, k // 2)]), 0.01 * abs(start), 1e-12)
    thr = start + 2.0 * scale
    i = k - 1
    while i > 0 and cvs[i] > thr:
        i -= 1
    return 0.5 * (cts[i] + cts[i + 1])


def departure_onset(cts, cvs, base, noise):
    """Midpoint bracketing the first reading that leaves the plateau for good:
    it rises above the threshold and never settles back to rest on it."""
    thr = base + 2.0 * noise
    n = len(cvs)
    for i in range(1, n - 3):
        if cvs[i] > thr and all(cvs[j] > thr for j in range(i, i + 4)):
            return 0.5 * (cts[i - 1] + cts[i])
    return None




def split_candidates(n):
    if n <= 2 * MAX_SPLITS:
        return range(3, n - 3)
    step = n / float(MAX_SPLITS)
    return sorted({3 + int(i * step) for i in range(MAX_SPLITS)
                   if 3 + int(i * step) < n - 3})


def find_change(cts, cvs, P):
    n = len(cts)
    overall_span = cts[-1] - cts[0]
    whole_rss = flat_rss(seg_sums(P, 0, n))
    best = None
    for k in split_candidates(n):
        pre = make_seg(cts, cvs, P, 0, k)
        post = make_seg(cts, cvs, P, k, n)
        if not confirmed(pre, post, overall_span):
            continue
        lab = label_of(pre, post, cvs, k)
        if lab is None:
            continue
        score = (whole_rss - (pre.rss + post.rss)) / max(whole_rss, 1e-18)
        if best is None or score > best[0]:
            best = (score, lab, pre, post, k)
    return best


def onset_of(cts, cvs, pre, post, k, lab):
    """Midpoint bracketing where the elevation began at or before the split."""
    if lab == SPIKE:
        return climb_onset(cts, cvs, pre, post, k)
    if lab == RISE:
        return rise_onset(cts, cvs, pre, k)
    return depart_onset(cts, cvs, pre, k)


def rule_c(cts, cvs):
    """Rule C: a clear upward departure only at the very end with 2..5 elevated
    active readings and too little time left to confirm it."""
    n = len(cts)
    for tail_n in range(2, TAIL_MAX + 1):
        j = n - tail_n
        if j < 6:
            break
        rest = cvs[:j]
        scale = robust_scale(rest)
        if min(cvs[j:]) > median(rest) + 4.0 * scale:
            mid = 0.5 * (cts[j - 1] + cts[j])
            return cts[-1] - mid < 7.0
    return False




def classify(ts, vs):
    if len(ts) < 4:
        return INSUFFICIENT, None
    ats, avs, cts, cvs = clean(ts, vs)
    if len(ats) < 15 or ats[-1] - ats[0] < 14.0:
        return INSUFFICIENT, None
    P = prefix(cts, cvs)
    best = find_change(cts, cvs, P)
    if best is None:
        if rule_c(cts, cvs):
            return INSUFFICIENT, None
        return NO_CHANGE, None
    _, lab, pre, post, k = best
    onset = onset_of(cts, cvs, pre, post, k, lab)
    if onset is None:
        return NO_CHANGE, None
    onset = min(max(onset, ts[0]), ts[-1])
    return lab, onset


def solve(ts, vs):
    label, onset = classify(list(ts), list(vs))
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as fh:
            case = json.load(fh)
        result = solve(case["timestamps"], case["values"])
        stem = name[: -len(".in")]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as fh:
            fh.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    sys.exit(main())
