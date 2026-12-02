# vibration-trend-classifier

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/zjp2198/vibration-trend-classifier/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/zjp2198/vibration-trend-classifier/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A program that classifies vibration trend shapes and estimates the onset time from irregularly sampled vibration amplitudes. Entry for make.fun's "Vibration Trend Classification and Onset Estimation" bounty, $20 in USDC, free to enter.

`main.py` reads one JSON line `{"timestamps": [...], "values": [...]}` from `MAKEFUN_INPUT_DIR/<id>.in` and writes `{"label": ..., "onset_time": ...}` to `MAKEFUN_OUTPUT_DIR/<id>.out`. Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`.

## Method

Pure Python standard library, deterministic, runs in ~0.2 s on 30,000 readings:

1. Split off low "floor" readings logged while the sensor is inactive (a large log-gap below the median), so only active readings are judged.
2. Apply the insufficient-data rules on the active readings (fewer than 15, or spanning under 14 days); a clear departure confined to the last 2–5 active readings spanning under 7 days is also insufficient data (rule C).
3. Despike isolated single-reading glitches, then compress the active log-amplitudes into robust median bins.
4. Scan the bins for the earliest sustained departure from the early baseline, then refine the onset from the level just before the trigger. A rise's onset is re-found as the start of the sustained climb (a flat recurring operating level above baseline is not a rise); a spike's onset is the first bin to clear a higher bar above baseline.
5. Classify the shape from the post-onset levels: a peak that returns most of the way toward baseline is a spike, a level still climbing at the end (or a second step later that persists) is a sustained rise, otherwise a step onto a stable plateau.

Dev set: 8/8 cases pass, 100/100 points under the kit's local grader.

## Run it

```sh
MAKEFUN_INPUT_DIR=/path/to/inputs MAKEFUN_OUTPUT_DIR=/path/to/outputs python3 main.py
```

No dependencies, Python 3.13 only (stdlib only).

---

<sub>Entered on [make.fun](https://make.fun/?ref=8dpfem9v&utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>
