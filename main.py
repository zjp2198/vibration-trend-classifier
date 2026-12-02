"""Vibration trend classification and onset estimation.

Reads one case (timestamps + values, irregularly sampled vibration
amplitudes) from MAKEFUN_INPUT_DIR/<id>.in and writes
{"label": ..., "onset_time": ...} to MAKEFUN_OUTPUT_DIR/<id>.out.

Method (pure standard library, deterministic, O(n log n)):
  1. Split off low "floor" readings logged while the sensor is inactive
     (a large log-gap below the median), so only active readings are judged.
  2. Apply the insufficient-data rules on the active readings (fewer than
     15, or spanning under 14 days).
  3. Despike isolated single-reading glitches, then compress the active
     log-amplitudes into robust median bins.
  4. Rule C, checked directly: a clear departure confined to the last
     2-5 active readings spanning under 7 days is insufficient data.
  5. Scan the bins for the earliest sustained departure from the early
     baseline (the level must stay up, or be a big multi-day peak).
     Refine the onset from the level just before the trigger: the first
     bin to clear the pre-change level by 0.20 log. A rise's onset is
     then re-found as the start of the sustained climb (a flat recurring
     operating level above baseline is not a rise); a spike's onset is
     the first bin to clear a higher bar above baseline.
  6. Classify the shape from the post-onset levels: a peak that returns
     most of the way toward baseline is a spike, a level still climbing
     at the end (or a second step later that persists) is a sustained
     rise, otherwise a step onto a stable plateau.
"""

import json
import math
import os
import sys

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)

CAP = 0.4  # cap on one bin's loss: transients must not rule the fit


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def separate_floor(times, values):
    """Return indices of active readings, dropping low floor readings.

    The floor is a tight low cluster separated from the active values by
    a large multiplicative gap. Guard against mistaking a genuine low
    baseline for the floor: a low cluster that is one contiguous initial
    block with only a modest ratio to the later level is kept (it may be
    the pre-step baseline), unless its values are tiny in absolute terms.
    """
    n = len(values)
    if n < 4:
        return list(range(n))
    order = sorted(range(n), key=lambda i: values[i])
    sv = [values[i] for i in order]
    p60 = sv[int(0.6 * (n - 1))]
    best_ratio = 1.0
    best_k = -1
    for k in range(n - 1):
        a, b = sv[k], sv[k + 1]
        if a <= 0 or b <= 0:
            continue
        if a >= p60:
            break
        ratio = b / a
        if ratio > best_ratio:
            best_ratio = ratio
            best_k = k
    if best_k < 0 or best_ratio < 1.5:
        return list(range(n))
    low_vals = sv[: best_k + 1]
    high_vals = sv[best_k + 1 :]
    if len(low_vals) < 3 or len(high_vals) < 3:
        return list(range(n))
    if len(low_vals) > 0.6 * n:
        return list(range(n))
    if low_vals[-1] > 0.45 * median(high_vals):
        return list(range(n))
    low_idx = set(order[: best_k + 1])
    high_idx = set(order[best_k + 1 :])
    low_times = [times[i] for i in low_idx]
    high_times = [times[i] for i in high_idx]
    if max(low_times) < min(high_times):
        # Low cluster is one initial block: a step from a low baseline
        # looks the same, so only split when the ratio is large or the
        # low values are tiny in absolute terms (a sensor floor).
        ratio = median(high_vals) / low_vals[-1]
        if ratio < 8.0 and low_vals[-1] > 0.25:
            return list(range(n))
    return sorted(high_idx)


def despike(times, y):
    """Flag isolated single-reading glitches (True = keep)."""
    n = len(y)
    keep = [True] * n
    for i in range(n):
        neigh = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < n and j != i:
                neigh.append(y[j])
        if len(neigh) < 3:
            continue
        m = median(neigh)
        if abs(y[i] - m) <= 0.9:
            continue
        # Both immediate neighbours must agree with the local median,
        # so a short transient (several readings) is never flagged.
        ok = True
        for j in (i - 1, i + 1):
            if 0 <= j < n and abs(y[j] - m) > 0.3:
                ok = False
        if ok:
            keep[i] = False
    return keep


def make_bins(times, y, target=80):
    """Compress into robust median bins: (bin time, bin log-level)."""
    n = len(times)
    if n == 0:
        return []
    chunk = max(3, n // target)
    bins = []
    i = 0
    while i < n:
        j = min(n, i + chunk)
        bins.append((median(times[i:j]), median(y[i:j])))
        i = j
    return bins


def linfit(xs, ys):
    """Least-squares line (slope, intercept); one outlier-drop refit."""
    n = len(xs)
    if n < 2:
        return 0.0, (ys[0] if ys else 0.0)
    for _ in range(2):
        mx = sum(xs) / n
        my = sum(ys) / n
        sxx = sum((x - mx) ** 2 for x in xs)
        if sxx <= 0:
            return 0.0, my
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
        inter = my - slope * mx
        keep = [
            k for k in range(n) if abs(ys[k] - (slope * xs[k] + inter)) <= 0.3
        ]
        if len(keep) >= 2 and len(keep) < n:
            xs = [xs[k] for k in keep]
            ys = [ys[k] for k in keep]
            n = len(xs)
            continue
        return slope, inter
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        return 0.0, my
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return slope, my - slope * mx


def two_piece_loss(bt, bl, b):
    """Capped-L1 loss of flat-before-b + linear-after-b; also the fit."""
    pre = bl[:b]
    pre_level = median(pre)
    post_t = bt[b:]
    post_l = bl[b:]
    slope, inter = linfit(post_t, post_l)
    loss = 0.0
    for i in range(b):
        loss += min(abs(bl[i] - pre_level), CAP)
    for i in range(b, len(bt)):
        loss += min(abs(bl[i] - (slope * bt[i] + inter)), CAP)
    return loss, pre_level, slope, inter


def refine_onset(bt, bl, b1):
    """Pin the onset at the first bin clearly above the pre-change level.

    The pre-change level is the median of the ten bins before the scan's
    trigger (robust to transients and to operating levels that come and
    go). The first bin more than 0.20 in log above it is where the
    departure really starts: operating levels sit below that line, and a
    genuine step, rise or spike crosses it at its onset.
    Returns (onset bin, pre-change level)."""
    nb = len(bt)
    lo = max(0, b1 - 10)
    window = bl[lo:b1] or bl[:b1] or bl
    pre_level = median(window)
    start = max(0, b1 - 3)
    for j in range(start, nb):
        if bl[j] > pre_level + 0.20:
            return j, median(bl[:j]) if j > 0 else pre_level
    return b1, median(bl[:b1])


def find_breakpoint(bt, bl):
    """Best two-piece breakpoint; (index, loss, pre_level, slope)."""
    nb = len(bt)
    if nb < 7:
        return -1, 0.0, 0.0, 0.0
    flat = median(bl)
    loss0 = sum(min(abs(v - flat), CAP) for v in bl)
    best_b, best_loss = -1, None
    best = (0.0, 0.0)
    for b in range(3, nb - 2):
        loss, pre_level, slope, inter = two_piece_loss(bt, bl, b)
        if best_loss is None or loss < best_loss:
            best_b, best_loss = b, loss
            best = (pre_level, slope)
    return best_b, best_loss, best[0], best[1], loss0


def refine_rise_onset(bt, bl, b1):
    """Climb start for a sustained rise: the first bin where the level
    starts climbing steadily and keeps going. A flat operating level
    that sits above the early baseline (e.g. a recurring higher level)
    has no climb, so this ignores it even when the scan triggered on
    it. Returns the onset bin index, or None if no climb is found."""
    nb = len(bt)
    start = max(1, b1 - 3)
    for i in range(start, nb - 5):
        slope, _ = linfit(bt[i : i + 3], bl[i : i + 3])
        rise3 = bl[i + 2] - bl[i]
        # The climb must continue past the first three bins: a jump to
        # a recurring higher operating level flattens out, while a real
        # rise keeps going.
        continued = bl[i + 5] - bl[i + 2] > 0.10
        if slope > 0.008 and rise3 > 0.10 and bl[i + 4] - bl[i] > 0.25 and continued:
            return i
    return None


def refine_spike_onset(bt, bl, b1, pre_level):
    """First bin that clears a high bar above the pre-change level.
    A spike's true onset is where the level first jumps well above
    baseline; a lower bar would catch the preceding operating level."""
    start = max(1, b1 - 3)
    for i in range(start, len(bt)):
        if bl[i] - pre_level > 0.30:
            return i
    return None


def classify(times, values):
    n = len(times)
    if n == 0:
        return "insufficient_data", None
    pairs = sorted(
        (t, v)
        for t, v in zip(times, values)
        if isinstance(t, (int, float)) and isinstance(v, (int, float))
        and math.isfinite(t) and math.isfinite(v) and v > 0
    )
    if not pairs:
        return "insufficient_data", None
    ts = [p[0] for p in pairs]
    vs = [p[1] for p in pairs]

    # --- active readings (drop the inactive floor) ---
    act = separate_floor(ts, vs)
    at = [ts[i] for i in act]
    av = [vs[i] for i in act]

    # --- rules A and B (glitches count as active readings) ---
    if len(at) < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    y = [math.log(v) for v in av]
    keep = despike(at, y)
    ft = [at[i] for i in range(len(at)) if keep[i]]
    fy = [y[i] for i in range(len(at)) if keep[i]]
    if len(ft) < 10:
        ft, fy = at, y

    # --- rule C, direct check: a clear departure only at the very end ---
    # Walk back from the end over the continuous run of elevated
    # readings. A real step/rise has a long elevated run; a spike's run
    # extends back through its peak; only a 2-5 reading tail that sits
    # < 7 days from its start is rule C. The elevation must be clear
    # (> 0.40 log) so a late operating-level wobble (up to ~0.26 log
    # plus noise) does not extend the tail run.
    _span = ft[-1] - ft[0] if len(ft) > 1 else 0.0
    _early = [fy[i] for i in range(len(ft)) if ft[i] < ft[0] + 0.5 * _span]
    if len(_early) >= 5:
        _base = median(_early)
        _j = len(ft)
        while _j > 0 and fy[_j - 1] - _base > 0.40:
            _j -= 1
        _tail_n = len(ft) - _j
        if 2 <= _tail_n <= 5 and _j > 0:
            _mid = 0.5 * (ft[_j - 1] + ft[_j])
            if ft[-1] - _mid < 7.0:
                return "insufficient_data", None

    bins = make_bins(ft, fy)
    nb = len(bins)
    if nb < 5:
        return "no_change", None
    bt = [b[0] for b in bins]
    bl = [b[1] for b in bins]

    # Smoothed levels (3-bin rolling median) for shape decisions.
    sm = []
    for i in range(nb):
        lo = max(0, i - 1)
        hi = min(nb, i + 2)
        sm.append(median(bl[lo:hi]))

    # --- earliest sustained departure from the early baseline ---
    # A departure is real when the next few bins sit clearly above the
    # level before it, and the elevation then persists (a step or a rise)
    # or is a big multi-day peak (a spike). Operating levels that come
    # back down, and brief restart transients, fail one of the two.
    onset = None
    pre_level = median(bl)
    for b1 in range(4, nb - 3):
        l1 = median(bl[:b1])
        l2 = median(bl[b1 : b1 + 3])
        if l2 - l1 <= 0.16:
            continue
        l2b = median(bl[b1 + 1 : b1 + 5])
        sustained = l2b - l1 > 0.12
        spike = False
        if not sustained:
            peak = max(sm[b1:])
            if peak - l1 > 0.40:
                hi = l1 + 0.35
                first = None
                last = None
                count = 0
                for i in range(len(at)):
                    if at[i] >= bt[b1] and keep[i] and math.log(av[i]) > hi:
                        if first is None:
                            first = at[i]
                        last = at[i]
                        count += 1
                if (
                    first is not None
                    and first - bt[b1] < 3.0
                    and last - first >= 2.0
                    and count >= 4
                ):
                    spike = True
        if sustained or spike:
            b_star, pre_level = refine_onset(bt, bl, b1)
            onset = 0.5 * (bt[b_star - 1] + bt[b_star])
            break
    if onset is None:
        return "no_change", None
    onset = min(max(onset, ts[0]), ts[-1])

    # --- rule C and shape, computed from a candidate onset bin ---
    def finalize(onset_bin):
        pre = median(bl[:onset_bin]) if onset_bin > 0 else median(bl)
        onset_t = 0.5 * (bt[onset_bin - 1] + bt[onset_bin]) \
            if onset_bin > 0 else bt[0]
        onset_t = min(max(onset_t, ts[0]), ts[-1])
        # Rule C: departure only at the very end, 2-5 readings, < 7 days.
        tail = [at[i] for i in range(len(at)) if at[i] >= onset_t and keep[i]]
        if 2 <= len(tail) <= 5 and (at[-1] - onset_t) < 7.0:
            return "insufficient_data", None
        # Shape from post-onset levels.
        post = [i for i in range(nb) if bt[i] >= onset_t]
        if len(post) < 3:
            post = [i for i in range(nb) if bt[i] >= bt[max(0, nb - 3)]]
        peak_level = max(sm[i] for i in post)
        end_level = median(sm[-3:])
        # Spike: elevation peaks, then the level returns most of the way
        # toward baseline by the end.
        elevated = [bt[i] for i in post if sm[i] > pre + 0.18]
        elev_span = (max(elevated) - min(elevated)) if len(elevated) >= 2 else 0.0
        elev_count = sum(
            1 for i in range(len(at)) if at[i] >= onset_t and keep[i]
            and math.log(av[i]) > pre + 0.18
        )
        if (
            peak_level - pre > 0.30
            and end_level - pre < 0.5 * (peak_level - pre)
            and elev_span >= 2.0
            and elev_count >= 4
        ):
            return "spike_recovery", onset_t
        # Sustained rise: the level keeps climbing through the end. A
        # ramp that reaches a plateau and then stays flat is a step, so
        # test the late trend; a second step later in the post period
        # also counts (a rise in two stages).
        post_times = [bt[i] for i in post]
        post_levels = [sm[i] for i in post]
        post_span = post_times[-1] - post_times[0] if len(post_times) > 1 else 0.0
        slope_all, _ = linfit(post_times, post_levels)
        late = [i for i in post if bt[i] >= post_times[0] + 0.6 * post_span] \
            if post_span > 0 else post
        late_slope, _ = linfit(
            [bt[i] for i in late], [sm[i] for i in late]
        ) if len(late) >= 3 else (0.0, 0.0)
        late_base = median(
            [sm[i] for i in post if bt[i] < post_times[0] + 0.75 * post_span]
            or [post_levels[0]]
        )
        late_rise = end_level - late_base
        second = False
        if len(post) >= 7:
            b2, loss2, pre2, _, loss02 = find_breakpoint(
                [bt[i] for i in post], [bl[i] for i in post]
            )
            if b2 > 0 and loss2 < 0.8 * loss02:
                peak2 = max(sm[i] for i in post[b2:])
                late2 = median(sm[-3:])
                # A genuine second step stays up: recurring operating
                # levels come back down, so the level after the break
                # must persist.
                after2 = [sm[i] for i in post[b2:]]
                if (
                    peak2 - pre2 > 0.25
                    and late2 - pre2 > 0.20
                    and median(after2) - pre2 > 0.20
                    and min(sm[-3:]) - pre2 > 0.10
                ):
                    second = True
        if (slope_all * post_span > 0.25 and (late_slope > 0.002 or late_rise > 0.10)) \
                or second:
            return "sustained_rise", onset_t
        return "step_stable", onset_t

    onset_bin, pre_level = refine_onset(bt, bl, b1)
    label, onset_t = finalize(onset_bin)
    # The onset refinement depends on the shape: a rise's onset is
    # where the climb starts (a flat operating level above baseline is
    # not a rise), and a spike's onset is where it first jumps well
    # above baseline. Re-run the shape check with the refined onset.
    if label == "sustained_rise":
        ob2 = refine_rise_onset(bt, bl, b1)
        if ob2 is not None and ob2 != onset_bin:
            label, onset_t = finalize(ob2)
    elif label == "spike_recovery":
        ob2 = refine_spike_onset(bt, bl, b1, pre_level)
        if ob2 is not None and ob2 != onset_bin:
            label, onset_t = finalize(ob2)
    return label, onset_t


def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    label, onset = classify(data["timestamps"], data["values"])
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(fn for fn in os.listdir(in_dir) if fn.endswith(".in"))
    if not names:
        sys.stderr.write("no .in file in %s\n" % in_dir)
        return 1
    for fn in names:
        stem = fn[: -len(".in")]
        process_file(
            os.path.join(in_dir, fn), os.path.join(out_dir, stem + ".out")
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
