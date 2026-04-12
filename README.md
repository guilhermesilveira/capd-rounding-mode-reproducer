# CAPD rounding-mode reproducer

Minimal private reproducer extracted from OBJ-09 / PUB-13 work.

## What this shows

This repository captures a very small deterministic example of a mixed CAPD + plain-`double` failure mode:

- a singleton raw p=36 seed (`raw-p36-02592`) that refines successfully under `FE_TONEAREST` but fails under `FE_UPWARD`
- a 2-row monolithic trigger/victim fixture where
  - row 1 certifies with CAPD
  - row 2 then starts under `FE_UPWARD` and fails in Newton refinement
- the same 2-row fixture succeeds when the program resets to `FE_TONEAREST` before each row

## Files

- `src/rounding_scan.cpp` — plain-`double` Newton/refinement scanner under a chosen IEEE rounding mode
- `src/monolithic_probe.cpp` — monolithic CAPD-linked refine+certify probe with `fegetround()` logging
- `fixtures/minimal_singleton.tsv` — one-row pure rounding-sensitive witness
- `fixtures/minimal_pair.tsv` — 2-row trigger/victim monolithic reproducer
- `results/expected/summary.json` — extracted expected result snapshot
- `results/expected/report.md` — human-readable summary

## Build requirements

- C++17 compiler
- CAPD build with `capd-config`

By default the Makefile expects CAPD as a sibling checkout:

- `CAPD_DIR ?= ../capd`
- `CAPD_CONFIG ?= $(CAPD_DIR)/build/bin/capd-config`

Override them if needed.

## Commands

```bash
make doctor
make run
```

`make run` produces:

- `results/generated/singleton_nearest.tsv`
- `results/generated/singleton_upward.tsv`
- `results/generated/minimal_pair_base.tsv`
- `results/generated/minimal_pair_reset.tsv`

## Expected behavior

### Singleton

`fixtures/minimal_singleton.tsv` contains `raw-p36-02592`.

Expected outcome:
- nearest: `OK`
- upward: `NT_FAIL`

### Pair

`fixtures/minimal_pair.tsv` contains:
1. trigger `raw-p36-00002`
2. victim `raw-p36-02592`

Expected outcome without reset:
- trigger certifies
- victim starts with `round_before_row=FE_UPWARD`
- victim refine status is `NT_FAIL`

Expected outcome with `--reset-nearest-before-row`:
- victim starts with `round_before_row=FE_TONEAREST`
- victim refine status is `OK`
- victim certification is `CERTIFIED`

## Purpose

This repo is intended to support follow-up work:
1. check CAPD docs/examples/reference expectations about rounding-state restoration
2. decide whether this is expected caller responsibility, a documentation gap, or a CAPD bug / surprising behavior worth reporting upstream
