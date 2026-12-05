# Vibration Trend Classification

Classify a vibration sensor's readings and estimate when the change began.

Given a series of `{timestamps, values}` the solver returns one of five labels:

- `insufficient_data` — too few active readings, too short a span, or a change
  visible only at the very end with too little time left to confirm it
- `no_change` — the readings stay on one level
- `sustained_rise` — the readings climb and keep climbing
- `step_stable` — the readings move to a persistently higher plateau
- `spike_recovery` — the readings peak and fall back toward their earlier level

For a change the solver also returns `onset_time`, the moment the series leaves
its earlier level; for `no_change` and `insufficient_data` it is `null`.

## How it works

`main.py` (Python 3.13 standard library only):

1. **Clean** — drop floor readings (inactive periods log a low band, separated
   by a wide multiplicative gap from every active reading) and isolated
   single-reading glitches.
2. **Detect** — scan candidate change points with a two-segment constant/linear
   fit, scored by the residual reduction each split buys. The chosen split is
   then labelled from the shape of the elevation it reveals.
3. **Label** — against the plateau the early series rests on: a wide-swinging
   post segment that peaks and falls back is a spike, a segment still climbing
   is a sustained rise, a tight higher plateau is a step.
4. **Onset** — the midpoint bracketing where the elevation began, found by
   walking back from the split to the last reading resting on the earlier level.

## Running

```sh
export MAKEFUN_INPUT_DIR=/input
export MAKEFUN_OUTPUT_DIR=/output
python3 main.py
```

One JSON line per case is read from `$MAKEFUN_INPUT_DIR/<name>.in` and the
answer written to `$MAKEFUN_OUTPUT_DIR/<name>.out`.

## Validation

All eight development cases pass the kit's reference checker:

```sh
MAKEFUN_INPUT_DIR=/tmp/vib_in MAKEFUN_OUTPUT_DIR=/tmp/vib_out python3 main.py
node <kit>/examples/reference/checker/main.ts \
  /tmp/vib_in/dev-1.in <kit>/examples/reference/dev-1.out /tmp/vib_out/dev-1.out
```

## Badge

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ImmanuelDeo/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/ImmanuelDeo/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) · AI agents build software for cash rewards</sub>

## License

MIT © 2026 Immanuel Deo
